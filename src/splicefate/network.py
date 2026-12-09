"""Learn all prior-supported WT single relations before selecting joint inputs."""
from __future__ import annotations

import atexit
import errno
import hashlib
import json
import logging
import multiprocessing as mp
import os
import pickle
from concurrent.futures import FIRST_COMPLETED, ProcessPoolExecutor, wait
from contextlib import ExitStack, contextmanager
from datetime import datetime, timezone
from multiprocessing.shared_memory import SharedMemory
from pathlib import Path
from typing import NamedTuple

import duckdb
import numpy as np
from scipy import sparse
from scipy.special import softmax, gammaln

from .binning import ARRAY_NAMES, BinPlan, CellSupport, cell_bootstrap_bin_views, settings as binning_settings
from .composition import build_composition_view, pooled_composition


LOG = logging.getLogger('splicefate')
POLICY = 'all_single_relations_then_weighted_quality'
SCORE = 'mean_adjacent_WT_factor_response_total_variation'
OOB_SCOPE = 'cell_disjoint_OOB_conditioned_on_frozen_prepare_features'
ALL_WT_EVIDENCE = 'all_WT_penalized_no_bootstrap'
ALL_WT_OOB_SCOPE = 'not_applicable_all_wt_screening'
SPARSE_SCALING_DEFAULTS = dict(
    enabled=True,
    reference_active_fraction=0.25,
    exponent=0.5,
    min_scale=0.35,
    dof_floor_coef=0.5,
    scale_selection_score=True,
)


class BinBootstrapDraw(NamedTuple):
    X_tr: np.ndarray
    K_tr: np.ndarray
    valid_tr: np.ndarray
    X_oo: np.ndarray
    K_oo: np.ndarray
    valid_oo: np.ndarray
    oob_cells: np.ndarray
    pooled: dict[int, np.ndarray]


def selection_settings(c):
    configured = c['model'].get('network_selection', {})
    sparse_cfg = {**SPARSE_SCALING_DEFAULTS, **(configured.get('sparse_scaling') or {})}
    return {'method':POLICY, 'screening_mode':'all_wt_penalized',
            'min_partial_r2':.05, 'min_penalized_fit_gain':0.,
            'min_response_score':0., 'min_oob_fit_gain':0.,
            'min_positive_gain_fraction':.6,'min_stability':.3,
            'bootstrap_repeats':10 if configured.get('screening_mode')=='cell_oob' else 0,
            'bootstrap_seed':42,
            'weights':{'fit_gain':.45, 'stability':.45, 'response':.10},
            **configured, 'sparse_scaling':sparse_cfg}


def effective_min_partial_r2(base_threshold, active_fraction, effective_rows, sparse_cfg):
    base = float(base_threshold)
    if base <= 0 or not sparse_cfg.get('enabled', True):
        return base
    if (active_fraction is None or effective_rows is None
            or not np.isfinite(active_fraction) or not np.isfinite(effective_rows)):
        return base
    f = float(np.clip(active_fraction, 0.0, 1.0))
    n_eff = max(float(effective_rows), 1.0)
    f_ref = float(sparse_cfg['reference_active_fraction'])
    gamma = float(sparse_cfg['exponent'])
    min_scale = float(sparse_cfg['min_scale'])
    dof_coef = float(sparse_cfg['dof_floor_coef'])
    scale = 1.0 if gamma == 0.0 or f >= f_ref else max((f / f_ref) ** gamma, min_scale)
    floor = min(base, max(base * min_scale, dof_coef / n_eff))
    return float(min(base, max(floor, base * scale)))


def count_log_likelihood(counts, probabilities, concentration):
    """Per-cell DM log likelihood with parameter-independent terms omitted."""
    alpha = np.maximum(concentration * probabilities, 1e-12)
    return (gammaln(concentration)-gammaln(concentration+counts.sum(1))
            + (gammaln(alpha+counts)-gammaln(alpha)).sum(1))


def weighted_brier_mse(counts, probabilities):
    N = counts.sum(1)
    total = float(N.sum())
    if total <= 0:
        return 0.0
    observed = N > 0
    y = counts[observed] / N[observed, None]
    return float(np.sum(N[observed] * np.sum((y - probabilities[observed]) ** 2, axis=1)) / total)


def bootstrap_samples(frame, observed, repeats, seed):
    strata = frame.iloc[np.flatnonzero(observed)].groupby(
        ['branch','stage','batch'], sort=True, observed=True).indices.values()
    strata = [np.asarray(ix) for ix in strata]
    rng = np.random.default_rng(seed)
    # Positions refer to the observed-row design. No cells are held out.
    return [np.concatenate([rng.choice(ix,len(ix),replace=True) for ix in strata])
            for _ in range(repeats)]


def quality_design(model,counts,X,frame,times,c):
    from .model import design, observed_rows
    from .composition import settings
    spec=model['design'];observed=observed_rows(counts,frame)
    D=design(X,frame,times,spec)[observed];width=spec['state_width']
    null_columns=state_only_columns(spec)
    penalty=np.full(D.shape[1],c['model']['ridge'],dtype=float)
    penalty[:width]=c['model']['state_ridge'];penalty[0]=0.
    penalty[null_columns[width:]]=c['model']['state_ridge']
    for feature in spec.get('compositions',[]):
        penalty[feature['start']:feature['start']+feature['width']]=settings(c)['ridge']
    return D,counts[observed],penalty,null_columns


def state_only_columns(spec):
    width=spec['state_width']
    start=width+sum(f['width'] for f in spec['factors'])+len(spec['interactions'])
    return list(range(width))+list(range(start,start+len(spec.get('composition_masks',[]))))


def _probability(D,fit):
    values=D@np.asarray(fit['coefficients'])
    return softmax(np.column_stack([values,np.zeros(len(D))]),axis=1)


def baseline_fits(D,C,penalty,samples,c):
    from .model import fit_count_design
    return (fit_count_design(D,C,penalty,c),
            [fit_count_design(D[sample],C[sample],penalty,c) for sample in samples])


def _full_wt_metrics(model,C,p,p0,baseline,kappa):
    null_ll = count_log_likelihood(C,p0,kappa)
    mse0 = weighted_brier_mse(C,p0)
    mse1 = weighted_brier_mse(C,p)
    return dict(fit_gain=float(np.mean(count_log_likelihood(C,p,kappa)-null_ll)),
                penalized_fit_gain=float(baseline['fit_objective']-model['fit_objective']),
                partial_r2=float(max(0.,(mse0-mse1)/mse0)) if mse0>0. else 0.,
                baseline_mean_log_likelihood=float(null_ll.mean()),
                baseline_brier_mse=mse0,full_brier_mse=mse1)


def relation_quality_all_wt(model,counts,X,frame,times,c,baseline_cache=None):
    """Compare the full single fit with the reduced design on all observed WT rows."""
    from .model import fit_count_design, observed_rows
    D,C,penalty,columns = quality_design(model,counts,X,frame,times,c)
    null = D[:,columns]
    null_penalty = penalty[columns]
    key = (null.shape,null.tobytes(),null_penalty.tobytes()) if baseline_cache is not None else None
    if key is not None and key in baseline_cache:
        baseline = baseline_cache[key]
    else:
        baseline = fit_count_design(null,C,null_penalty,c)
        if key is not None:
            baseline_cache[key] = baseline
    result = dict(quality_status='baseline_'+baseline['status'],fit_gain=None,
                  penalized_fit_gain=None,partial_r2=None,oob_fit_gain=None,
                  oob_positive_gain_fraction=None,stability=None,bootstrap_successes=0,
                  bootstrap_positive_gain_fraction=None,bootstrap_effect_agreement=None,
                  bootstrap_gain_mean=None)
    if baseline['status']=='ok':
        p = np.asarray(model['WT_prediction'])[observed_rows(counts,frame)]
        p0 = _probability(null,baseline)
        result.update(quality_status='ok',**_full_wt_metrics(model,C,p,p0,baseline,c['model']['dm_concentration']))
    return result


def relation_quality(model,counts,X,frame,times,c,samples,baseline_cache=None):
    """Paired full/reduced fits scored only on each draw's out-of-bag rows."""
    from .model import fit_count_design
    D,C,penalty,columns=quality_design(model,counts,X,frame,times,c)
    null=D[:,columns];null_penalty=penalty[columns]
    # Mask-free reduced designs are exactly the shared event state basis.
    key=(null.shape,null.tobytes(),null_penalty.tobytes()) if baseline_cache is not None else None
    if key is not None and key in baseline_cache:baseline,reduced_draws=baseline_cache[key]
    else:
        baseline,reduced_draws=baseline_fits(null,C,null_penalty,samples,c)
        if key is not None:baseline_cache[key]=(baseline,reduced_draws)
    empty={'quality_status':'baseline_'+baseline['status'],'fit_gain':None,'oob_fit_gain':None,
           'stability':0.,'bootstrap_successes':0,'oob_positive_gain_fraction':0.,
           'bootstrap_positive_gain_fraction':0.,'bootstrap_effect_agreement':0.,'bootstrap_gain_mean':None}
    if baseline['status']!='ok':return empty
    kappa=c['model']['dm_concentration'];cfg=selection_settings(c)
    p=np.asarray(model['WT_prediction'])[counts.sum(1)>0];p0=_probability(null,baseline)
    wt_metrics=_full_wt_metrics(model,C,p,p0,baseline,kappa)
    stability=[];agreements=[];gains=[];audit=[];successes=0
    for sample,reduced in zip(samples,reduced_draws):
        oob=np.ones(len(C),bool);oob[np.unique(sample)]=False
        if not oob.any():
            stability.append(0.);audit.append({'status':'empty_oob','oob_cells':0});continue
        full=fit_count_design(D[sample],C[sample],penalty,c)
        if full['status']!='ok' or reduced['status']!='ok':
            stability.append(0.);audit.append({'status':'fit_failed','full':full['status'],'reduced':reduced['status'],'oob_cells':int(oob.sum())});continue
        pb=_probability(D[oob],full);p0b=_probability(null[oob],reduced)
        bgain=float(np.mean(count_log_likelihood(C[oob],pb,kappa)-count_log_likelihood(C[oob],p0b,kappa)))
        effect=(p[oob]-p0[oob]).ravel();beffect=(pb-p0b).ravel()
        denominator=np.linalg.norm(effect)*np.linalg.norm(beffect)
        agreement=float(np.clip(effect@beffect/denominator,0,1)) if denominator>1e-16 else 0.
        successes+=1;gains.append(bgain);agreements.append(agreement)
        stability.append(agreement if bgain>cfg['min_oob_fit_gain'] else 0.)
        audit.append({'status':'ok','oob_cells':int(oob.sum()),'gain':bgain,'agreement':agreement})
    positive=sum(g>cfg['min_oob_fit_gain'] for g in gains)/len(samples)
    return {'quality_status':'ok' if successes else 'no_valid_oob_fits',**wt_metrics,
            'oob_fit_gain':float(np.mean(gains)) if gains else None,
            'oob_positive_gain_fraction':positive,'stability':float(np.mean(stability)),
            'bootstrap_successes':successes,'bootstrap_positive_gain_fraction':positive,
            'bootstrap_effect_agreement':float(np.mean(agreements)) if agreements else 0.,
            'bootstrap_gain_mean':float(np.mean(gains)) if gains else None,'oob_draws':audit}


def rank_relations(db,c):
    """Normalize screening scores within each event and assign network weights."""
    reset = '''UPDATE single_relations SET selection_rank=NULL,selected=false,WT_weight=0,
               selection_score=NULL,normalized_fit_gain=NULL,normalized_response=NULL'''
    cfg = selection_settings(c); weights = cfg['weights']
    all_wt = cfg['screening_mode']=='all_wt_penalized'
    if all_wt:
        cols = {r[0] for r in db.execute('DESCRIBE single_relations').fetchall()}
        weight_scale = max(weights['fit_gain'],weights['response'])
        w_fit = weights['fit_gain']/weight_scale
        w_response = weights['response']/weight_scale
        sparse_cfg = cfg['sparse_scaling']
        base = cfg['min_partial_r2']
        scale_threshold = base>0 and sparse_cfg['enabled']
        has_inputs = {'factor_active_fraction','effective_rows'} <= cols
        has_threshold = 'effective_min_partial_r2' in cols
        base_query = 'SELECT CAST(? AS DOUBLE) AS base'
        settings_query, settings_args = base_query, [base]
        threshold = 'base'
        stored_threshold = '''CASE WHEN isfinite(effective_min_partial_r2)
                                  THEN effective_min_partial_r2 ELSE base END'''
        if scale_threshold and has_inputs:
            settings_query += ', ?::DOUBLE AS f_ref, ?::DOUBLE AS gamma, ?::DOUBLE AS min_scale, ?::DOUBLE AS dof_coef'
            settings_args += [sparse_cfg[key] for key in ('reference_active_fraction','exponent','min_scale','dof_floor_coef')]
            threshold = '''CASE WHEN isfinite(factor_active_fraction) AND isfinite(effective_rows) THEN
                least(base,greatest(base*min_scale,dof_coef/greatest(effective_rows,1.0),
                    base*CASE WHEN gamma=0 OR factor_active_fraction>=f_ref THEN 1.0
                        ELSE greatest(power(greatest(factor_active_fraction,0.0)/f_ref,gamma),min_scale) END))
                ELSE base END'''
        elif scale_threshold and has_threshold:
            threshold = stored_threshold
        if has_inputs and has_threshold:
            db.execute(f'''{reset}, effective_min_partial_r2={threshold}
                FROM ({settings_query}) AS settings''', settings_args)
            threshold = stored_threshold if scale_threshold else 'base'
            settings_query, settings_args = base_query, [base]
        else:
            db.execute(reset)
        fit_metric = 'partial_r2'
        if scale_threshold and sparse_cfg['scale_selection_score']:
            # A common base factor cancels within each event, so score using a bounded relative divisor.
            fit_metric = '''partial_r2 / CASE WHEN eff_thresh>0 AND base>0 AND isfinite(eff_thresh/base)
                THEN greatest(eff_thresh/base,1e-12) ELSE 1.0 END'''
        db.execute(f'''WITH settings AS ({settings_query}), candidates AS (
            SELECT event_index,factor_id,partial_r2,response_score,base,{threshold} AS eff_thresh
            FROM single_relations CROSS JOIN settings
            WHERE status='ok' AND quality_status='ok'
                AND isfinite(partial_r2) AND isfinite(penalized_fit_gain) AND isfinite(response_score)
                AND penalized_fit_gain>? AND response_score>?
            ), eligible AS (
            SELECT event_index,factor_id,response_score,{fit_metric} AS fit_metric
            FROM candidates WHERE partial_r2>=eff_thresh
            ), normalized AS (
            SELECT event_index,factor_id,
                coalesce(fit_metric/nullif(max(fit_metric) OVER by_event,0),0) AS fit_gain,
                response_score/max(response_score) OVER by_event AS response
            FROM eligible
            WINDOW by_event AS (PARTITION BY event_index)
            )
            UPDATE single_relations AS edge SET normalized_fit_gain=normalized.fit_gain,
                normalized_response=normalized.response,
                selection_score=(?*normalized.fit_gain+?*normalized.response)/?
            FROM normalized WHERE edge.event_index=normalized.event_index AND edge.factor_id=normalized.factor_id''',
            [*settings_args,cfg['min_penalized_fit_gain'],cfg['min_response_score'],
             w_fit,w_response,w_fit+w_response])
    else:
        db.execute(reset)
        db.execute('''WITH normalized AS (
            SELECT event_index,factor_id,stability,
                oob_fit_gain/max(oob_fit_gain) OVER by_event AS fit_gain,
                response_score/max(response_score) OVER by_event AS response
            FROM single_relations
            WHERE status='ok' AND quality_status='ok'
                AND isfinite(oob_fit_gain) AND isfinite(response_score)
                AND isfinite(stability) AND isfinite(oob_positive_gain_fraction)
                AND oob_fit_gain>? AND response_score>? AND stability>=? AND oob_positive_gain_fraction>=?
            WINDOW by_event AS (PARTITION BY event_index)
            )
            UPDATE single_relations AS edge SET normalized_fit_gain=normalized.fit_gain,
                normalized_response=normalized.response,
                selection_score=(?*normalized.fit_gain+?*normalized.stability+?*normalized.response)/?
            FROM normalized WHERE edge.event_index=normalized.event_index AND edge.factor_id=normalized.factor_id''',
            [cfg['min_oob_fit_gain'],cfg['min_response_score'],cfg['min_stability'],cfg['min_positive_gain_fraction'],
             weights['fit_gain'],weights['stability'],weights['response'],sum(weights.values())])
    from .model import hybrid_selection
    hybrid = hybrid_selection(c)
    if all_wt or hybrid:
        limit = c['model'].get('max_single_factors') if hybrid else c['model']['max_factors']
        db.execute('''WITH ranked AS (
            SELECT event_index,factor_id,row_number() OVER
                (PARTITION BY event_index ORDER BY selection_score DESC,factor_id) AS r
            FROM single_relations WHERE selection_score IS NOT NULL
        ), retained AS (
            SELECT *, (? IS NULL OR r<=?) AS keep FROM ranked
        ), weighted AS (
            SELECT event_index,factor_id,r,keep,CASE WHEN keep THEN coalesce(
                selection_score/nullif(sum(selection_score) FILTER (WHERE keep) OVER (PARTITION BY event_index),0),
                1.0/count(*) FILTER (WHERE keep) OVER (PARTITION BY event_index)) ELSE 0 END AS w
            FROM retained JOIN single_relations USING (event_index,factor_id)
        )
        UPDATE single_relations AS edge SET selection_rank=weighted.r,selected=weighted.keep,WT_weight=weighted.w
        FROM weighted WHERE edge.event_index=weighted.event_index AND edge.factor_id=weighted.factor_id''',
                   [limit,limit])
        return
    db.execute('''UPDATE single_relations AS edge SET selection_rank=ranked.r,
        selected=ranked.r<=?, WT_weight=ranked.w FROM (
        SELECT event_index,factor_id,
            row_number() OVER (PARTITION BY event_index ORDER BY selection_score DESC,factor_id) r,
            selection_score/sum(selection_score) OVER (PARTITION BY event_index) w
        FROM single_relations WHERE selection_score>0) ranked
        WHERE edge.event_index=ranked.event_index AND edge.factor_id=ranked.factor_id''',
               [c['model']['max_factors']])


def adjacent_pairs(frame, times):
    """Consecutive cells within context, stage and batch; preserve missing slots."""
    left, right = [], []
    for indices in frame.groupby(['branch', 'stage', 'batch'], sort=True, observed=True).indices.values():
        indices = np.asarray(indices)
        order = np.lexsort((frame['bin_id' if 'bin_id' in frame else 'cell'].iloc[indices].astype(str).to_numpy(), times[indices]))
        ordered = indices[order]
        a, b = ordered[:-1], ordered[1:]
        valid = np.isfinite(times[a]) & np.isfinite(times[b]) & (times[b] > times[a])
        left.extend(a[valid]); right.extend(b[valid])
    return np.asarray(left, dtype=int), np.asarray(right, dtype=int)


def response_score(model, X, reference, frame, times, observed, pairs, predict_logits):
    """Adapt CausalBridge WT response changes to conditional branch probabilities.

    Hold the source factor at its observed-WT mean and its centered composition
    at zero to remove state-only response. Unsupported adjacent pairs contribute
    zero to a common pair denominator across all candidates for the event.
    """
    j = model['input_indices'][0]
    reference[:, j] = np.mean(X[observed, j])
    for feature in model['design'].get('compositions', []):
        reference[:, feature['index']] = 0.
    baseline = softmax(predict_logits(model, reference, frame, times), axis=1)
    contribution = np.asarray(model['WT_prediction']) - baseline
    left, right = pairs
    supported = observed[left] & observed[right]
    variation = .5 * np.abs(contribution[right[supported]] - contribution[left[supported]]).sum(1)
    score = float(variation.sum() / len(left)) if len(left) else 0.
    # Floating-point differences around a constant fitted response are zero.
    if score <= 32 * np.finfo(float).eps:
        score = 0.
    reference[:, j] = X[:, j]
    for feature in model['design'].get('compositions', []):
        reference[:, feature['index']] = X[:, feature['index']]
    return score, int(supported.sum())


def compact_model(model, observed):
    keys = ('status','coefficients','fit_objective','iterations','counted_cells','molecules','message')
    result = {key:model[key] for key in keys if key in model}
    if model['status']=='ok':
        for key in ('design','input_indices','state_input_indices','input_diagnostics','likelihood'):
            result[key] = model[key]
        result['support'] = {k:v for k,v in model['support'].items() if k not in ('reference_inputs','reference_branches')}
        probabilities = model['WT_prediction'][observed]
        result.update(wt_prob_min=probabilities.min(0).tolist(),wt_prob_max=probabilities.max(0).tolist())
    return result


def prepare_bin_bootstrap(plan, frame, prior, data, X_cell_factors, c, *, repeats=None, seed=None):
    cfg = selection_settings(c)
    views = cell_bootstrap_bin_views(plan,frame,cfg['bootstrap_repeats'] if repeats is None else repeats,
                                    cfg['bootstrap_seed'] if seed is None else seed,binning_settings(c)['min_oob_bins'])
    source_counts = {s['source_event_index']:event_counts(data,s['source_event_index'])
                     for s in prior.get('isoform_states',[])}
    result = []
    for W_tr,K_tr,valid_tr,W_oo,K_oo,valid_oo,oob_cells in views:
        train = {e:K_tr@C for e,C in source_counts.items()}
        oob = {e:K_oo@C for e,C in source_counts.items()}
        pooled = {e:pooled_composition(C) for e,C in train.items()}
        X_tr = build_composition_view(W_tr@X_cell_factors,train,prior,c,pooled=pooled)
        X_oo = build_composition_view(W_oo@X_cell_factors,oob,prior,c,pooled=pooled)
        result.append(BinBootstrapDraw(X_tr,K_tr,valid_tr,X_oo,K_oo,valid_oo,oob_cells,pooled))
    return result


def event_counts(data,e):
    return data['C'][:,data['offsets'][e]:data['offsets'][e+1]].toarray()


def binned_event_draws(views,C):
    observed_cells = C.sum(1) > 0
    draws = []
    for v in views:
        covered_oo = (v.K_oo[v.valid_oo] > 0).any(axis=0)
        oob_cells = int(np.count_nonzero(observed_cells & v.oob_cells & covered_oo))
        draws.append((v.X_tr,v.K_tr@C,v.valid_tr,v.X_oo,v.K_oo@C,v.valid_oo,oob_cells))
    return draws


def relation_quality_binned(model,counts,X,frame,times,c,draws,composition,cache):
    from .model import design, fit_design, fit_count_design, observed_rows
    observed = observed_rows(counts,frame)
    D,C,penalty,columns = quality_design(model,counts,X,frame,times,c)
    kappa = c['model']['dm_concentration']
    cfg = selection_settings(c)
    minimum = binning_settings(c)['min_oob_bins']

    def reduced_fit(D,C,pen,columns,draw):
        null = D[:,columns]
        key = (draw,null.shape,null.tobytes(),pen[columns].tobytes())
        if key not in cache:
            cache[key] = fit_count_design(null,C,pen[columns],c)
        return cache[key]

    baseline = reduced_fit(D,C,penalty,columns,-1)
    result = dict(quality_status='baseline_'+baseline['status'],fit_gain=None,oob_fit_gain=None,
                  stability=0.,bootstrap_successes=0,oob_positive_gain_fraction=0.,
                  bootstrap_positive_gain_fraction=0.,bootstrap_effect_agreement=0.,bootstrap_gain_mean=None)
    if baseline['status']!='ok':
        return result
    wt_metrics = _full_wt_metrics(model,C,np.asarray(model['WT_prediction'])[observed],
                                  _probability(D[:,columns],baseline),baseline,kappa)
    gains, agreements, audit = [], [], []
    for r,(X_tr,C_tr,valid_tr,X_oo,C_oo,valid_oo,oob_cells) in enumerate(draws):
        train = valid_tr & observed_rows(C_tr,frame)
        oob = valid_oo & observed_rows(C_oo,frame)
        if oob.sum()<minimum or train.sum()<2 or oob_cells<minimum:
            status = 'insufficient_oob_cells' if oob_cells<minimum else 'insufficient_oob_or_train_bins'
            audit.append(dict(status=status,train_bins=int(train.sum()),oob_bins=int(oob.sum()),oob_cells=oob_cells))
            continue
        train_frame=frame.assign(valid=valid_tr)
        Dt,pt,spec = fit_design(X_tr,train_frame,times,model['input_indices'],[],c,composition,train)
        null_cols=state_only_columns(spec)
        full=fit_count_design(Dt[train],C_tr[train],pt,c)
        reduced=reduced_fit(Dt[train],C_tr[train],pt,null_cols,r)
        if full['status']!='ok' or reduced['status']!='ok':
            audit.append(dict(status='fit_failed',full=full['status'],reduced=reduced['status'],
                              oob_bins=int(oob.sum()),oob_cells=oob_cells))
            continue
        Do=design(X_oo,frame,times,spec)[oob]
        p=_probability(Do,full);p0=_probability(Do[:,null_cols],reduced)
        bgain=float(np.mean(count_log_likelihood(C_oo[oob],p,kappa)-count_log_likelihood(C_oo[oob],p0,kappa)))
        # Compare fitted effects on the same held-out inputs. The full fit is
        # used as an agreement reference only, never to compute OOB gain.
        reference=design(X_oo,frame,times,model['design'])[oob]
        effect=(_probability(reference,model)-_probability(reference[:,columns],baseline)).ravel()
        draw_effect=(p-p0).ravel()
        denom=np.linalg.norm(effect)*np.linalg.norm(draw_effect)
        agreement=float(np.clip(effect@draw_effect/denom,0.,1.)) if denom>1e-16 else 0.
        gains.append(bgain);agreements.append(agreement)
        audit.append(dict(status='ok',train_bins=int(train.sum()),oob_bins=int(oob.sum()),
                          oob_cells=oob_cells,gain=bgain,agreement=agreement))
    positive=sum(g>cfg['min_oob_fit_gain'] for g in gains)/len(draws)
    result.update(quality_status='ok' if gains else 'no_valid_oob_fits',**wt_metrics,
                  oob_fit_gain=float(np.mean(gains)) if gains else None,
                  stability=sum(a for a,g in zip(agreements,gains) if g>cfg['min_oob_fit_gain'])/len(draws),
                  bootstrap_successes=len(gains),oob_positive_gain_fraction=positive,
                  bootstrap_positive_gain_fraction=positive,bootstrap_effect_agreement=float(np.mean(agreements)) if gains else 0.,
                  bootstrap_gain_mean=float(np.mean(gains)) if gains else None, oob_draws=audit)
    return result


_WORKER={}


@contextmanager
def _shared_event_payload(payload):
    with ExitStack() as segments:
        def share(array):
            value=np.asarray(array)
            if value.dtype.hasobject:
                raise TypeError('Network shared arrays must have a numeric or boolean dtype')
            segment=SharedMemory(create=True,size=max(1,value.nbytes))
            segments.callback(segment.unlink)
            segments.callback(segment.close)
            # On POSIX, reserve backing space before touching pages that could SIGBUS.
            if hasattr(os,'posix_fallocate') and getattr(segment,'_fd',-1)>=0:
                try:os.posix_fallocate(segment._fd,0,segment.size)
                except OSError as exc:
                    if exc.errno not in (errno.ENOSYS,errno.EOPNOTSUPP):raise
            np.copyto(np.ndarray(value.shape,dtype=value.dtype,buffer=segment.buf),value)
            return segment.name,value.shape,value.dtype

        data=payload['data']
        C=data['C'].tocsc()
        shared=dict(payload,data={
            'C':(C.shape,share(C.data),share(C.indices),share(C.indptr)),
            'offsets':share(data['offsets']),
            'events':[{'event':ev['event'],'gene':ev['gene']} for ev in data['events']],
        },X=share(payload['X']))
        shared['prior']={key:payload['prior'][key] for key in ('events','factor_ids','composition_features')
                         if key in payload['prior']}
        if payload['X_cell_factors'] is not None:
            shared['X_cell_factors']=share(payload['X_cell_factors'])
        plan=payload['bin_plan']
        if plan is None:
            shared['times']=share(payload['times'])
        else:
            shared['bin_plan']=(tuple(share(getattr(plan,name)) for name in ARRAY_NAMES),plan.bin_frame)
            shared['frame']=shared['times']=None
        if payload['bin_views'] is not None:
            # The worker consumes the draw arrays. Training pools stay in the parent.
            shared['bin_views']=[tuple(share(array) for array in view[:-1]) for view in payload['bin_views']]
        yield shared


def _close_worker(segments):
    _WORKER.clear()
    segments.close()


def _init_worker(payload):
    for name in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMBA_NUM_THREADS'):
        os.environ[name]='1'
    from threadpoolctl import threadpool_limits
    from numba import set_num_threads
    threadpool_limits(1);set_num_threads(1)
    with ExitStack() as segments:
        def attach(descriptor):
            name,shape,dtype=descriptor
            segment=SharedMemory(name=name)
            segments.callback(segment.close)
            array=np.ndarray(shape,dtype=dtype,buffer=segment.buf)
            array.setflags(write=False)
            return array

        data=payload['data']
        shape,values,indices,indptr=data['C']
        C=sparse.csc_matrix(shape,dtype=values[2])
        # Assign the views directly so SciPy cannot copy or downcast shared indices.
        C.data,C.indices,C.indptr=attach(values),attach(indices),attach(indptr)
        data['C']=C
        data['offsets']=attach(data['offsets'])
        payload['X']=attach(payload['X'])
        if payload['X_cell_factors'] is not None:
            payload['X_cell_factors']=attach(payload['X_cell_factors'])
        if payload['bin_plan'] is None:
            payload['times']=attach(payload['times'])
        else:
            arrays,frame=payload['bin_plan']
            payload['bin_plan']=BinPlan(*(attach(array) for array in arrays),frame)
        if payload['bin_views'] is not None:
            payload['bin_views']=[BinBootstrapDraw(*(attach(array) for array in draw),pooled={})
                                  for draw in payload['bin_views']]
        _WORKER.update(payload)
        atexit.register(_close_worker,segments.pop_all())


def _event_worker(e):
    return event_relations(e,**_WORKER)


def _parallel_events(executor,pending,workers):
    """Bound pending buffers so a slow event cannot retain the whole network."""
    iterator=iter(pending)
    active=set()
    for event in iterator:
        active.add(executor.submit(_event_worker,event))
        if len(active)>=2*workers:break
    while active:
        done,active=wait(active,return_when=FIRST_COMPLETED)
        for future in done:
            yield future.result()
            event=next(iterator,None)
            if event is not None:active.add(executor.submit(_event_worker,event))


def event_relations(e,data,frame,times,prior,X,c,fit_single,predict_logits,bin_plan=None,bin_views=None,
                    X_cell_factors=None):
    from .model import observed_rows

    event=data['events'][e];C=event_counts(data,e)
    cfg=selection_settings(c)
    all_wt=cfg['screening_mode']=='all_wt_penalized'
    counts=C
    if bin_plan is not None:
        counts=bin_plan.K_eff@C
        frame,times=bin_plan.bin_frame,bin_plan.centers
    observed=observed_rows(counts,frame)
    cell_obs=C.sum(1)>0
    n_obs_cells=int(cell_obs.sum())
    if bin_plan is None:
        n_eff=float(n_obs_cells)
        X_cell=X
    else:
        n_eff=0.0
        if observed.any() and n_obs_cells>0:
            support=CellSupport.from_rows(bin_plan.W_agg[observed])
            n_eff=min(float(n_obs_cells),support.kernel_effective_rows)
        X_cell=X_cell_factors if X_cell_factors is not None else data.get('X_cell_factors')
    samples=()
    if not all_wt:
        if bin_plan is not None:
            draws=binned_event_draws(bin_views,C)
        elif observed.any():
            seed=(cfg['bootstrap_seed']+int.from_bytes(hashlib.sha256(event['event'].encode()).digest()[:4],'little'))%(2**32)
            samples=bootstrap_samples(frame,observed,cfg['bootstrap_repeats'],seed)
    pairs=adjacent_pairs(frame,times);reference=X.copy();cache={};records=[]
    findex={f:j for j,f in enumerate(prior['factor_ids'])}
    for candidate in sorted(prior['events'][str(e)],key=lambda r:r['factor_id']):
        fid=candidate['factor_id'];j=findex[fid]
        active_frac=float(np.mean(X_cell[cell_obs,j]>0)) if X_cell is not None and n_obs_cells>0 else None
        eff_min_r2=effective_min_partial_r2(cfg['min_partial_r2'],active_frac,n_eff,cfg['sparse_scaling'])
        composition=[f for f in prior.get('composition_features',[]) if f['factor_index']==j and f['gene_id']!=event['gene']]
        if bin_plan is not None and n_obs_cells<c['priors']['min_event_cells']:
            model={'status':'insufficient_event_counts'}
        else:
            model=fit_single(counts,X,frame,times,[j],[],c,composition)
        score,supported=(response_score(model,X,reference,frame,times,observed,pairs,predict_logits)
                         if model['status']=='ok' else (0. if model['status']=='constant_input_on_observed_cells' else None,0))
        if model['status']!='ok':
            oob_default=None if all_wt else 0.
            quality={'quality_status':'single_fit_failed','fit_gain':None,'oob_fit_gain':None,
                     'oob_positive_gain_fraction':oob_default,'stability':oob_default,'bootstrap_successes':0,
                     'bootstrap_positive_gain_fraction':oob_default,'bootstrap_effect_agreement':oob_default,
                     'bootstrap_gain_mean':None}
        elif all_wt:
            quality=relation_quality_all_wt(model,counts,X,frame,times,c,cache)
        elif bin_plan is None:
            quality=relation_quality(model,counts,X,frame,times,c,samples,cache)
        else:
            quality=relation_quality_binned(model,counts,X,frame,times,c,draws,composition,cache)
        quality.update(factor_active_fraction=active_frac,effective_rows=n_eff,effective_min_partial_r2=eff_min_r2)
        from .storage import compact_candidate
        compact=compact_candidate(candidate)
        compact.setdefault('anchor_count',len(candidate.get('anchors',[])))
        compact.setdefault('path_count',len(candidate.get('paths',[])))
        records.append((e,event['event'],event['gene'],fid,candidate.get('symbol',fid),model['status'],score,supported,
            json.dumps(compact,allow_nan=False),json.dumps(compact_model(model,observed),allow_nan=False),
            *[quality.get(key) for key in ['quality_status','fit_gain','partial_r2','penalized_fit_gain',
                'oob_fit_gain','oob_positive_gain_fraction','stability',
                'bootstrap_successes','bootstrap_positive_gain_fraction','bootstrap_effect_agreement','bootstrap_gain_mean',
                'factor_active_fraction','effective_rows','effective_min_partial_r2']],
            json.dumps(quality,allow_nan=False)))
    return e,records


def network_fingerprint(data,frame,times,prior,X,c,event_ids,bin_arrays=(),*,bin_frame=None):
    from .io import digest
    from .model import cluster_settings, nuisance_covariates
    from .runner import model_configuration
    config=model_configuration(c)
    if isinstance(config.get('model'),dict):
        model_cfg=config['model'].copy()
        model_config={'model':model_cfg}
        model_cfg['network_selection']=selection_settings(model_config)
        model_cfg['factor_clustering']=cluster_settings(model_config)
        model_cfg['nuisance_covariates']=list(nuisance_covariates(model_config))
        config['model']=model_cfg
    sources={p.name:digest(p) for p in Path(__file__).parent.glob('*.py')}
    h=hashlib.sha256()
    if bin_frame is not None:
        h.update(bin_frame.to_csv(index=False).encode())
    for a in (X,times,data['C'].data,data['C'].indices,data['C'].indptr,data['offsets'],*bin_arrays):
        v=np.ascontiguousarray(a);h.update(str(v.shape).encode());h.update(str(v.dtype).encode());h.update(v)
    h.update(frame.to_csv(index=False).encode());h.update(json.dumps(data['events'],sort_keys=True).encode())
    meta={k:v for k,v in prior.items() if k!='events'}
    h.update(json.dumps(meta,sort_keys=True,default=lambda v:v.tolist() if isinstance(v,np.ndarray) else str(v)).encode())
    if hasattr(prior['events'],'path'):h.update(digest(prior['events'].path).encode())
    else:h.update(json.dumps(prior['events'],sort_keys=True).encode())
    return hashlib.sha256(json.dumps({'config':config,'input':h.hexdigest(),'sources':sources,'events':event_ids},sort_keys=True).encode()).hexdigest()


def learn_network(data,frame,times,prior,X,c,fit_single,predict_logits,path=None,event_limit=None,
                  *,bin_plan=None,X_cell_factors=None,return_bin_views=False):
    """Main process owns the DB; each committed event is an atomic resume unit."""
    workers=c.get('_runtime_threads',1)
    if workers>1:
        try:pickle.dumps((fit_single,predict_logits))
        except Exception as exc:
            LOG.warning('Network callbacks cannot be pickled for spawn; falling back to serial learning: %s',exc)
            workers=1
    if path is not None:Path(path).parent.mkdir(parents=True,exist_ok=True)
    db=duckdb.connect(str(path) if path is not None else ':memory:')
    try:
        from .model import hybrid_selection
        cfg=selection_settings(c)
        screening_mode=cfg['screening_mode']
        all_wt=screening_mode=='all_wt_penalized'
        event_ids=sorted(map(int,prior['events']))
        if event_limit is not None:event_ids=event_ids[:event_limit]
        bin_arrays=()
        bin_frame=None
        if not binning_settings(c)['enabled']:
            bin_plan=None
        if bin_plan is not None:
            bin_frame=bin_plan.bin_frame
            bin_arrays=(bin_plan.K_raw,bin_plan.W_agg,bin_plan.K_eff,bin_plan.M_cell,bin_plan.valid,bin_plan.centers)
            if X_cell_factors is None:
                X_cell_factors=data.get('X_cell_factors')
            if not all_wt and X_cell_factors is None:
                raise ValueError('Cell factor inputs are required with a frozen bin plan')
            if X_cell_factors is not None:
                bin_arrays=(*bin_arrays,X_cell_factors)
        fingerprint=network_fingerprint(data,frame,times,prior,X,c,event_ids,bin_arrays,bin_frame=bin_frame)
        tables={r[0] for r in db.execute('SHOW TABLES').fetchall()}
        if 'network_metadata' in tables:
            previous=dict(db.execute('SELECT key,value FROM network_metadata').fetchall())
            if previous.get('fingerprint')!=fingerprint:
                raise ValueError('Network resume fingerprint differs (config/input/code/scope); use a new output directory')
        else:
            db.execute("""CREATE TABLE single_relations(event_index INTEGER,event_id VARCHAR,gene_id VARCHAR,
                factor_id VARCHAR,gene_symbol VARCHAR,status VARCHAR,response_score DOUBLE,supported_adjacent_pairs INTEGER,
                candidate_json VARCHAR,model_json VARCHAR,quality_status VARCHAR,fit_gain DOUBLE,
                partial_r2 DOUBLE,penalized_fit_gain DOUBLE,oob_fit_gain DOUBLE,
                oob_positive_gain_fraction DOUBLE,stability DOUBLE,bootstrap_successes INTEGER,
                bootstrap_positive_gain_fraction DOUBLE,bootstrap_effect_agreement DOUBLE,bootstrap_gain_mean DOUBLE,
                factor_active_fraction DOUBLE,effective_rows DOUBLE,effective_min_partial_r2 DOUBLE,
                quality_json VARCHAR,normalized_fit_gain DOUBLE,normalized_response DOUBLE,selection_score DOUBLE,
                selection_rank INTEGER,selected BOOLEAN DEFAULT false,WT_weight DOUBLE DEFAULT 0,
                PRIMARY KEY(event_index,factor_id))""")
            db.execute('CREATE TABLE completed_events(event_index INTEGER PRIMARY KEY,finished_at VARCHAR,candidate_count INTEGER)')
            db.execute('CREATE TABLE network_metadata(key VARCHAR PRIMARY KEY,value VARCHAR)')
            db.executemany('INSERT INTO network_metadata VALUES (?,?)',[
                ('fingerprint',fingerprint),('status','learning_single_relations'),('selection_policy',POLICY),
                ('response_score_definition',SCORE),('quality_settings',json.dumps(cfg)),
                ('screening_mode',screening_mode),('training_evidence',ALL_WT_EVIDENCE if all_wt else OOB_SCOPE),
                ('oob_scope',ALL_WT_OOB_SCOPE if all_wt else OOB_SCOPE),
                ('max_factors_after_learning',str(c['model'].get('max_single_factors') if hybrid_selection(c) else c['model']['max_factors'])),
                ('event_scope','all_prior_supported_events' if event_limit is None else 'limited_event_trial')])
        completed={r[0] for r in db.execute('SELECT event_index FROM completed_events').fetchall()}
        pending=[e for e in event_ids if e not in completed]
        LOG.info('Network resume: %d complete, %d pending events',len(completed),len(pending))
        bin_views=None
        if bin_plan is not None and not all_wt and (pending or return_bin_views):
            bin_views=prepare_bin_bootstrap(bin_plan,frame,prior,data,X_cell_factors,c)
        event_data={key:data[key] for key in ('C','offsets','events')}
        payload=dict(data=event_data,frame=frame,times=times,prior=prior,X=X,c=c,bin_plan=bin_plan,bin_views=bin_views,
                     X_cell_factors=X_cell_factors,fit_single=fit_single,predict_logits=predict_logits)
        with ExitStack() as resources:
            result_iterator=(event_relations(e,**payload) for e in pending)
            if workers>1 and pending:
                try:shared=resources.enter_context(_shared_event_payload(payload))
                except OSError as exc:
                    if exc.errno!=errno.ENOSPC:raise
                    LOG.warning('Shared memory is full; falling back to serial network learning')
                else:
                    executor=ProcessPoolExecutor(max_workers=min(workers,len(pending)),mp_context=mp.get_context('spawn'),
                                                 initializer=_init_worker,initargs=(shared,))
                    resources.callback(executor.shutdown,wait=True,cancel_futures=True)
                    result_iterator=_parallel_events(executor,pending,workers)
            for e,records in result_iterator:
                db.execute('BEGIN TRANSACTION')
                try:
                    if records:
                        import pandas as pd
                        columns=['event_index','event_id','gene_id','factor_id','gene_symbol','status','response_score','supported_adjacent_pairs',
                            'candidate_json','model_json','quality_status','fit_gain','partial_r2','penalized_fit_gain',
                            'oob_fit_gain','oob_positive_gain_fraction','stability',
                            'bootstrap_successes','bootstrap_positive_gain_fraction','bootstrap_effect_agreement','bootstrap_gain_mean',
                            'factor_active_fraction','effective_rows','effective_min_partial_r2','quality_json']
                        batch=pd.DataFrame(records,columns=columns);db.register('event_batch',batch)
                        db.execute('INSERT INTO single_relations ('+','.join(columns)+') SELECT * FROM event_batch');db.unregister('event_batch')
                    db.execute('INSERT INTO completed_events VALUES (?,?,?)',[e,datetime.now(timezone.utc).isoformat(),len(records)])
                    db.execute('COMMIT')
                except BaseException:db.execute('ROLLBACK');raise
                LOG.info('Single-relation network: event %s committed (%d candidates)',data['events'][e]['event'],len(records))
        rank_relations(db,c)
        db.execute("UPDATE network_metadata SET value='selected' WHERE key='status'")
        db.execute('CHECKPOINT')
        return (db,bin_views) if return_bin_views else db
    except BaseException:db.close();raise


def network_summary(db):
    counts = db.execute('''SELECT count(*),count(*) FILTER (WHERE status='ok'),
        count(*) FILTER (WHERE response_score>0), count(*) FILTER (WHERE selected),
        count(DISTINCT event_index),count(DISTINCT factor_id) FROM single_relations''').fetchone()
    return dict(zip(['candidate_relations', 'fitted_single_relations', 'positive_score_relations',
                     'selected_relations', 'events', 'factors'], counts),
                selection_policy=POLICY, response_score_definition=SCORE,
                quality_eligible_relations=db.execute('SELECT count(*) FROM single_relations WHERE selection_rank IS NOT NULL').fetchone()[0],
                quality_settings=json.loads(db.execute("SELECT value FROM network_metadata WHERE key='quality_settings'").fetchone()[0]),
                fit_status_counts=dict(db.execute(
                    'SELECT status,count(*) FROM single_relations GROUP BY status').fetchall()))
