from __future__ import annotations
from collections.abc import Mapping
import hashlib
import importlib.metadata
import json
from pathlib import Path
import platform
import numpy as np
import pandas as pd
from scipy import sparse
import yaml


def dump(path, value):
    path = Path(path); path.parent.mkdir(parents=True, exist_ok=True)
    def convert(v):
        if isinstance(v, np.ndarray): return v.tolist()
        if isinstance(v, np.generic): return v.item()
        if isinstance(v, Path): return str(v)
        raise TypeError(type(v).__name__)
    tmp = path.with_suffix(path.suffix + '.tmp')
    tmp.write_text(json.dumps(value, indent=2, ensure_ascii=False, default=convert, allow_nan=False))
    tmp.replace(path)


def digest(path):
    with Path(path).open('rb') as f: return hashlib.file_digest(f, 'sha256').hexdigest()


def configuration(path):
    path = Path(path).resolve()
    config = yaml.safe_load(path.read_text())
    root = (path.parent / config.pop('project_root', '..')).resolve()
    for key, val in config['input'].items():
        if val is not None: config['input'][key] = str((root / val).resolve())
    if config['trajectory'].get('root_method')=='cytotrace':
        cfg=config['trajectory'].setdefault('cytotrace',{})
        cfg['source_dir']=str((root / cfg.get('source_dir','tools/CytoTRACE_official')).resolve())
        if '/' in cfg.get('rscript_binary','Rscript'):
            cfg['rscript_binary']=str((root / cfg['rscript_binary']).resolve())
    config['output'] = str((root / config['output']).resolve())
    config['_config_path'] = str(path)
    validate_config(config)
    return config


def _finite_number(value):
    limit=float(np.finfo(float).max)
    return type(value) in (int,float) and -limit<=value<=limit


def validate_config(c):
    if not isinstance(c['clustering'].get('enabled',True),bool):
        raise ValueError('clustering.enabled must be true or false')
    if c['input'].get('functional_feedback'):
        raise ValueError('Manual functional_feedback is retired; isoform composition responses are learned from WT counts')
    if c['trajectory']['method']!='dpt' or c['clustering']['fallback_pseudotime_method']!='dpt':
        raise ValueError('WT ordering uses DPT, including the shared/global small-cluster context')
    if c['trajectory'].get('root_method','stage') not in ('stage','cytotrace'):
        raise ValueError('trajectory.root_method must be stage or cytotrace')
    if c['trajectory'].get('root_method')=='cytotrace':
        cfg=c['trajectory']['cytotrace']
        for key,minimum,default in [('ncores',1,1),('subsample_size',2,1000)]:
            value=cfg.get(key,default)
            if type(value) is not int or value<minimum:
                raise ValueError(f'trajectory.cytotrace.{key} must be an integer >= {minimum}')
    if 'assembly' in c['input']:
        raise ValueError('assembly belongs at the top level, not in input paths')
    if c['assembly'] not in ('mm10','hg38'): raise ValueError('Event adapter requires native mm10 or hg38; no implicit liftover')
    if c['model'].get('count_unit','integer_umi') not in ('integer_umi','author_fractional_umi_estimates'):
        raise ValueError('Unsupported model.count_unit')
    for section,values,minimums in [
        ('normalization',c['normalization'],dict(hvg_count=1)),
        ('clustering',c['clustering'],dict(n_neighbors=1,n_pcs=1,min_cells_per_cluster=1,random_state=0)),
        ('clustering.paga',c['clustering']['paga'],dict(min_cells_per_lineage=1)),
        ('trajectory',c['trajectory'],dict(min_shared_events=1,reliability_events=1,min_component_cells=1)),
        ('priors',c['priors'],dict(max_partners_per_factor=1,window_bp=0,min_event_cells=1)),
        ('model',c['model'],dict(max_iterations=1,max_factors=1,max_interactions=0)),
    ]:
        for key,minimum in minimums.items():
            value=values.get(key)
            if type(value) is not int or value<minimum:
                raise ValueError(f'{section}.{key} must be an integer >= {minimum}')
    for section,keys in [
        ('normalization',('target_sum',)),
        ('clustering',('resolution',)),
        ('trajectory',('prior_strength',)),
        ('priors',('min_event_molecules',)),
        ('model',('ridge','interaction_ridge','state_ridge','dm_concentration')),
    ]:
        for key in keys:
            value=c[section].get(key)
            if not _finite_number(value) or value<=0:
                raise ValueError(f'{section}.{key} must be finite and positive')
    for section,key in [('priors','min_experiment_score'),('model','min_conditional_residual_sd')]:
        value=c[section].get(key)
        if not _finite_number(value) or value<0:
            raise ValueError(f'{section}.{key} must be finite and nonnegative')
    collinearity=c['model'].get('collinearity_threshold')
    if not _finite_number(collinearity) or not 0<collinearity<=1:
        raise ValueError('model.collinearity_threshold must be a finite number within (0,1]')
    for section,key,v in [('trajectory','splice_weight',c['trajectory']['splice_weight']),
                          ('priors','motif_pvalue',c['priors']['motif_pvalue']),
                          ('trajectory','velocity_weight',c['trajectory'].get('velocity_weight',0)),
                          ('clustering.paga','connectivity_threshold',
                           c['clustering']['paga'].get('connectivity_threshold'))]:
        if not _finite_number(v) or not 0<=v<=1:
            raise ValueError(f'{section}.{key} must be a finite number within [0,1]')
    if c['model']['response'] not in ('linear','spline'): raise ValueError('response must be linear or spline')
    from .binning import DEFAULTS as bin_defaults
    from .model import (ALL_STATE_COVARIATES, CLUSTER_DEFAULTS, DEFAULT_NUISANCE_COVARIATES,
                        DECONFOUNDING_DEFAULTS, GROUP_DEFAULTS)
    bins=c.setdefault('binning',{})
    model=c['model']
    covs=model.setdefault('nuisance_covariates',list(DEFAULT_NUISANCE_COVARIATES))
    if (not isinstance(covs,list)
            or any(not isinstance(cov,str) or cov not in ALL_STATE_COVARIATES for cov in covs)
            or len(set(covs))!=len(covs)):
        raise ValueError('model.nuisance_covariates must be a list of unique stage, batch, branch or context_time names')
    gates=model.setdefault('group_gates',{})
    if not isinstance(bins,dict) or not isinstance(gates,dict):
        raise ValueError('binning and model.group_gates must be mappings')
    for key,value in bin_defaults.items():
        bins.setdefault(key,value)
    for key,value in GROUP_DEFAULTS.items():
        gates.setdefault(key,value)
    clustering=model.setdefault('factor_clustering',{})
    if not isinstance(clustering,dict):
        raise ValueError('model.factor_clustering must be a mapping')
    deconf_path='model.factor_clustering.deconfounding'
    configured_deconf=clustering.get('deconfounding',{})
    if not isinstance(configured_deconf,Mapping):
        raise ValueError(f'{deconf_path} must be a mapping')
    unknown=set(configured_deconf)-set(DECONFOUNDING_DEFAULTS)
    if unknown:
        raise ValueError(f'Unknown {deconf_path} keys: {sorted(unknown, key=str)}')
    deconf={**DECONFOUNDING_DEFAULTS, **configured_deconf}
    for key in ('enabled','top_cluster_conditioning','within_partition_guard','temporal_lag_audit'):
        if type(deconf[key]) is not bool:
            raise ValueError(f'{deconf_path}.{key} must be boolean')
    for key,minimum in [('min_partition_rows',3),('temporal_max_lag',1)]:
        if type(deconf[key]) is not int or deconf[key]<minimum:
            raise ValueError(f'{deconf_path}.{key} must be an integer >= {minimum}')
    max_float=float(np.finfo(float).max)
    for key,low,high in [
        ('max_condition_number',1.0,1e12),
        ('min_marginal_slope',0.0,max_float),
        ('min_within_partition_corr',0.0,1.0),
        ('within_partition_conflict_scale',0.0,1.0),
        ('temporal_reverse_penalty',0.0,1.0),
        ('temporal_margin',0.0,1.0),
    ]:
        value=deconf[key]
        if type(value) not in (int,float) or not low<=value<=high:
            bounds=f'>= {low:g}' if high==max_float else f'within [{low:g},{high:g}]'
            raise ValueError(f'{deconf_path}.{key} must be finite and {bounds}')
    clustering['deconfounding']=deconf
    for key,value in CLUSTER_DEFAULTS.items():
        clustering.setdefault(key,value)
    for key in ('enabled','residualize_state','use_absolute_correlation'):
        if not isinstance(clustering[key],bool):
            raise ValueError(f'model.factor_clustering.{key} must be boolean')
    threshold=clustering['correlation_threshold']
    if type(threshold) not in (int,float) or not 0.0<=threshold<=1.0 or not np.isfinite(threshold):
        raise ValueError('model.factor_clustering.correlation_threshold must be finite and within [0,1]')
    if clustering['linkage'] not in ('average','complete','single'):
        raise ValueError('Invalid model.factor_clustering.linkage')
    if clustering['within_cluster_aggregation'] not in ('complex_envelope','weighted_mean'):
        raise ValueError('Invalid model.factor_clustering.within_cluster_aggregation')
    if not isinstance(clustering['weighting_mode'],str) or clustering['weighting_mode'] not in ('redundancy_discount','normalized_sum'):
        raise ValueError('Invalid model.factor_clustering.weighting_mode')
    model.setdefault('state_dependent',False)
    if not isinstance(bins['enabled'],bool) or bins['mode']!='fixed_gaussian':
        raise ValueError('binning requires a boolean enabled and mode fixed_gaussian')
    if not isinstance(model['state_dependent'],bool):
        raise ValueError('model.state_dependent must be boolean')
    if model.setdefault('selection_mode','all_passing_singles_hybrid') not in ('all_passing_singles_hybrid','top_k'):
        raise ValueError('Invalid model.selection_mode')
    limit=model.setdefault('max_single_factors',None)
    if limit is not None and (type(limit) is not int or limit<1):
        raise ValueError('model.max_single_factors must be null or a positive integer')
    model.setdefault('spline_knots',0)
    model.setdefault('output_cap_lambda',.25)
    for section,values,minimums in [
        ('binning',bins,dict(n_bins=1,min_cells_per_bin=1,min_support_cells=1,min_oob_bins=1)),
        ('model',model,dict(spline_knots=0)),
        ('model.group_gates',gates,dict(min_group_rows=1)),
    ]:
        for key,minimum in minimums.items():
            if type(values[key]) is not int or values[key]<minimum:
                raise ValueError(f'{section}.{key} must be an integer >= {minimum}')
    for section,values,bounds in [
        ('binning',bins,{'overlap_factor':(0.,np.inf)}),
        ('model',model,{'output_cap_lambda':(0.,np.inf)}),
        ('model.group_gates',gates,{'min_group_cell_ess':(0.,np.inf),'min_group_effective_rows':(0.,np.inf),
            'max_geometry_condition':(1.,np.inf),'min_group_oob_gain':(0.,np.inf),
            'min_group_positive_gain_fraction':(0.,1.),'min_group_penalized_gain':(0.,1.)}),
    ]:
        for key,(low,high) in bounds.items():
            value=values[key]
            if (type(value) not in (int,float) or not np.isfinite(value) or not low<=value<=high
                    or (key=='overlap_factor' and value==0) or (key=='min_group_penalized_gain' and value==1)):
                raise ValueError(f'Invalid {section}.{key}')
    from .network import selection_settings,POLICY
    configured_selection=model.get('network_selection',{})
    if not isinstance(configured_selection,dict):
        raise ValueError('model.network_selection must be a mapping')
    sparse_path='model.network_selection.sparse_scaling'
    if not isinstance(configured_selection.get('sparse_scaling',{}),Mapping):
        raise ValueError(f'{sparse_path} must be a mapping')
    selection=selection_settings(c);c['model']['network_selection']=selection
    sparse_cfg=selection['sparse_scaling']
    for key in ('enabled','scale_selection_score'):
        if not isinstance(sparse_cfg[key],bool):
            raise ValueError(f'{sparse_path}.{key} must be boolean')
    for key in ('reference_active_fraction','min_scale','exponent','dof_floor_coef'):
        value=sparse_cfg[key]
        fraction=key in ('reference_active_fraction','min_scale')
        if (isinstance(value,bool) or not isinstance(value,(int,float))
                or not 0<=value<=float(np.finfo(float).max) or (fraction and not 0<value<=1)):
            bounds='within (0,1]' if fraction else 'nonnegative'
            raise ValueError(f'{sparse_path}.{key} must be finite and {bounds}')
    if selection['method']!=POLICY:
        raise ValueError('model.network_selection.method must be '+POLICY)
    if selection['screening_mode'] not in ('all_wt_penalized','cell_oob'):
        raise ValueError('Invalid model.network_selection.screening_mode')
    all_wt=selection['screening_mode']=='all_wt_penalized'
    for key in ['min_response_score','min_oob_fit_gain','min_penalized_fit_gain']:
        minimum=selection[key]
        if isinstance(minimum,bool) or not isinstance(minimum,(int,float)) or not np.isfinite(minimum) or minimum<0:
            raise ValueError('model.network_selection.'+key+' must be finite and nonnegative')
    for key,minimum in [('bootstrap_repeats',0 if all_wt else 2),('bootstrap_seed',0)]:
        value=selection[key]
        if isinstance(value,bool) or not isinstance(value,int) or value<minimum:
            raise ValueError('Invalid model.network_selection.'+key)
    weights=selection['weights']
    if not isinstance(weights,dict) or set(weights)!={'fit_gain','stability','response'}:
        raise ValueError('network selection weights require fit_gain, stability and response')
    if any(isinstance(w,bool) or not isinstance(w,(int,float)) or not np.isfinite(w) or w<0 for w in weights.values()) or sum(weights.values())<=0:
        raise ValueError('network selection weights must be finite, nonnegative with positive sum')
    if all_wt and weights['fit_gain']+weights['response']<=0:
        raise ValueError('all_wt_penalized network selection weights require positive fit_gain + response')
    for key in ['min_positive_gain_fraction','min_stability','min_partial_r2']:
        v=selection[key]
        if isinstance(v,bool) or not isinstance(v,(int,float)) or not np.isfinite(v) or not 0<=v<=1:
            raise ValueError('model.network_selection.'+key+' must be within [0,1]')
    for section,key,minimum,default in [('priors','partner_hops',0,1),('model','max_event_branches',2,8),('model','support_neighbors',1,10)]:
        value=c[section].setdefault(key,default)
        if isinstance(value,bool) or not isinstance(value,int) or value<minimum:
            raise ValueError(section+'.'+key+' must be an integer >= '+str(minimum))
    extras=c['priors'].setdefault('extra_targets',[])
    if not isinstance(extras,list) or any(not isinstance(t,str) or not t.strip() for t in extras) or len(set(extras))!=len(extras):
        raise ValueError('priors.extra_targets must contain unique identifiers')
    if not isinstance(c['priors'].setdefault('restrict_partners_to_splicing_factors',True),bool):
        raise ValueError('priors.restrict_partners_to_splicing_factors must be boolean')
    if not isinstance(c['simulation'].setdefault('write_unchanged_cells',False),bool):
        raise ValueError('simulation.write_unchanged_cells must be boolean')
    threshold=c['simulation'].setdefault('min_delta_threshold',1e-4)
    if isinstance(threshold,bool) or not isinstance(threshold,(int,float)) or not np.isfinite(threshold) or threshold<0:
        raise ValueError('simulation.min_delta_threshold must be finite and nonnegative')
    if 'gene_limit' in c['simulation']:raise ValueError('simulation.gene_limit is retired; remove it')
    for key in ['divergence_limit','convergence_tolerance','structure_lambda','structure_prior_strength']:
        value=c['simulation'][key]
        if not _finite_number(value) or value<=0:
            raise ValueError('simulation.'+key+' must be finite and positive')
    quantile=model['support_distance_quantile']
    if not _finite_number(quantile) or not 0<quantile<=1:
        raise ValueError('model.support_distance_quantile must be a finite number within (0,1]')
    from .composition import settings
    iso_config=model.setdefault('isoform_state',{})
    if not isinstance(iso_config,dict):
        raise ValueError('model.isoform_state must be a mapping')
    iso=settings(c)
    if not isinstance(iso['restrict_to_splicing_factors'],bool):
        raise ValueError('model.isoform_state.restrict_to_splicing_factors must be boolean')
    for key in ('ridge','count_shrinkage','min_branch_molecules'):
        if not _finite_number(iso[key]) or iso[key]<=0:
            raise ValueError(f'model.isoform_state.{key} must be finite and positive')
    for section,values,minimums in [
        ('model.isoform_state',iso,dict(max_events_per_factor=1,
            min_branch_cells=1,min_joint_cells=1,min_joint_bins=1,max_branches=2)),
        ('simulation',c['simulation'],dict(max_rounds=1,max_chain_states=2)),
    ]:
        for key,minimum in minimums.items():
            if type(values[key]) is not int or values[key]<minimum:
                raise ValueError(f'{section}.{key} must be an integer >= {minimum}')
    model['isoform_state']=iso
    if c['trajectory'].get('S_calibration','composition') not in ('composition','intron_phase','hybrid'):
        raise ValueError('S_calibration must be composition, intron_phase or hybrid')
    if c['trajectory'].get('S_calibration') in ('intron_phase','hybrid'):
        ic=c['trajectory'].get('intron_phase')
        if not isinstance(ic,Mapping) or not ic:
            raise ValueError('trajectory.intron_phase must be a nonempty mapping')
        support_keys=('min_gene_cells','min_region_counts','min_shared_genes','reliability_genes')
        missing=set((*support_keys,'weight','reference_quantile','count_shrinkage'))-ic.keys()
        if missing:
            raise ValueError('Missing trajectory.intron_phase settings: '+', '.join(sorted(missing)))
        weight,quantile=ic['weight'],ic['reference_quantile']
        if not _finite_number(weight) or not 0<=weight<=1:
            raise ValueError('trajectory.intron_phase.weight must be a finite number within [0,1]')
        if not _finite_number(quantile) or not 0<=quantile<1:
            raise ValueError('trajectory.intron_phase.reference_quantile must be a finite number within [0,1)')
        for key in support_keys:
            if type(ic[key]) is not int or ic[key]<1:
                raise ValueError(f'trajectory.intron_phase.{key} must be a positive integer')
        if not _finite_number(ic['count_shrinkage']) or ic['count_shrinkage']<=0:
            raise ValueError('trajectory.intron_phase.count_shrinkage must be finite and positive')


def provenance(c, inputs):
    packages={}
    for name in ['numpy','scipy','pandas','scanpy','scikit-learn','palantir','duckdb','numba']:
        try: packages[name]=importlib.metadata.version(name)
        except importlib.metadata.PackageNotFoundError: packages[name]='missing'
    source=Path(__file__).parent
    files={str(p):digest(p) for p in sorted(source.glob('*')) if p.is_file() and p.suffix in ('.py','.R')}
    return {'schema':'splicefate-v0.3','training_regime':'strict_WT_only',
        'config':c,'inputs':{str(p):digest(p) for p in inputs},'source_sha256':files,
        'python':platform.python_version(),'packages':packages,
        'cell_split':'all_WT_cells; no heldout cells','effect_interpretation':'conditional_expression_proxy_scenario',
        'S_completion':False,'IR_training':False}


def aligned_cells(table, reference):
    if table['cell'].duplicated().any() or len(set(reference)) != len(reference):
        raise ValueError('Duplicate cell IDs')
    if set(table.cell) != set(reference): raise ValueError('Cell sets differ')
    return table.set_index('cell').loc[reference].reset_index()


def load_data(c):
    gp=Path(c['input']['genes']);ep=Path(c['input']['events'])
    cells=pd.read_csv(gp/'cells.tsv',sep='\t',dtype=str)
    if 'cell' not in cells:raise ValueError('cells.tsv requires a cell column')
    for name in ['stage','batch']:
        if name not in cells:cells[name]='unknown'
    if 'stage_order' not in cells:
        cells['stage_order']='0'
        if not c['trajectory'].get('root_cell'):cells['trajectory_direction_available']='false'
    if 'trajectory_direction_available' not in cells:cells['trajectory_direction_available']='true'
    genes=pd.read_csv(gp/'genes.tsv',sep='\t',dtype=str)
    if genes.gene.duplicated().any(): raise ValueError('Duplicate stable gene IDs')
    ec=pd.read_csv(ep/'cells.tsv',sep='\t',dtype=str)
    aligned_cells(ec,list(cells.cell))
    order=ec.set_index('cell').loc[cells.cell].index
    rowmap=pd.Index(ec.cell).get_indexer(order)
    G=sparse.load_npz(gp/'gene_counts.npz').tocsr()
    # Event operations slice columns; CSC avoids rescanning every cell library.
    C=sparse.load_npz(ep/'branch_counts.npz')
    C=C.tocsc() if np.array_equal(rowmap,np.arange(len(rowmap))) else C.tocsr()[rowmap].tocsc()
    offsets=np.load(ep/'branch_offsets.npy')
    events=json.loads((ep/'groups.json').read_text())
    if G.shape != (len(cells),len(genes)) or C.shape[0]!=len(cells): raise ValueError('Count axes differ')
    if len(offsets)!=len(events)+1 or offsets[0]!=0 or offsets[-1]!=C.shape[1] or np.any(np.diff(offsets)<2):
        raise ValueError('Invalid event branch offsets')
    for e,event in enumerate(events):
        if len(event['branches'])!=int(offsets[e+1]-offsets[e]):
            raise ValueError(f'Event {e} branch count differs from branch offsets')
    fractional=c['model'].get('count_unit','integer_umi')=='author_fractional_umi_estimates'
    if fractional:
        meta=json.loads((gp/'quantification.json').read_text())
        if meta.get('S_count_unit')!='author_fractional_umi_estimates' or meta.get('assembly')!=c['assembly'] or meta.get('validated') is not True:
            raise ValueError('Fractional source counts require validated matching quantification provenance')
    for label,X in [('G',G),('S',C)]:
        if np.any(X.data<0) or not np.all(np.isfinite(X.data)):
            raise ValueError('Finite nonnegative source counts required')
        if (label=='G' or not fractional) and not np.all(X.data==np.floor(X.data)):
            raise ValueError('Raw integer molecule counts required')
    library=np.asarray(G.sum(1)).ravel()
    if np.any(library<=0): raise ValueError('Zero complete library')
    scales=c['normalization']['target_sum']/library
    norms=ep/'normalization_factors.tsv'
    if norms.exists():
        old=aligned_cells(pd.read_csv(norms,sep='\t',dtype={'cell':str}),list(cells.cell))
        if not np.array_equal(library,old['complete_gene_UMI_library'].values):
            raise ValueError('Complete library differs from established normalization')
    hvg=pd.read_csv(ep/'genes.tsv',sep='\t',dtype=str).gene.tolist()
    if len(hvg)!=c['normalization']['hvg_count'] or not set(hvg)<=set(genes.gene):
        raise ValueError('Existing Seurat-v3 HVG axis mismatch; do not silently reselect')
    data={'cells':cells,'genes':genes,'G':G,'C':C,'offsets':offsets,'events':events,'scales':scales,'hvg':hvg}
    data['S_count_unit']='author_fractional_umi_estimates' if fractional else 'integer_umi'
    return data


def normalized(G,scales):
    x=G.multiply(scales[:,None]).tocsr().astype(float)
    x.data=np.log1p(x.data)
    return x

