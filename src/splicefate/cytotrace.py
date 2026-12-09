"""Official CytoTRACE 0.3.1 scores on complete gene counts for DPT roots."""
from __future__ import annotations
import logging
import os
from pathlib import Path
import shutil
import subprocess
import tempfile

import numpy as np
import pandas as pd
from scipy import sparse
from scipy.io import mmwrite

from .io import digest

LOG=logging.getLogger('splicefate')
OFFICIAL_SOURCE_SHA256='7dafcfa42c792eaffe1048f4716cb54105b31f2ad01c4f0c26868c10593b155d'


class _SourceIntegrityError(ValueError):
    """The official source failed validation for the entire run."""


class _RuntimeUnavailableError(RuntimeError):
    """The R runtime is unavailable for the entire run."""


def source_files(c):
    cfg=c['trajectory'].get('cytotrace',{})
    root=Path(cfg.get('source_dir',Path(__file__).resolve().parents[2]/'tools/CytoTRACE_official'))
    return [root/'R/CytoTRACE.R',root/'DESCRIPTION',root/'COPY_PROVENANCE.json']


def r_runtime(cfg):
    binary=os.environ.get('SPLICEFATE_RSCRIPT',str(cfg.get('rscript_binary','Rscript')))
    executable=shutil.which(binary)
    if not executable:raise _RuntimeUnavailableError('Rscript not found: '+binary)
    env=os.environ.copy()
    for name in ['R_HOME','R_ARCH','R_LIBS']:env.pop(name,None)
    prefix=Path(executable).absolute().parent.parent;library=prefix/'lib/R/library'
    # Respect system R installs; only select a prefix library if it exists.
    if library.is_dir():env.update(R_LIBS_USER=str(library),R_LIBS_SITE=str(library),LD_LIBRARY_PATH=str(prefix/'lib'))
    for name in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS']:env[name]='1'
    return executable,env,library


def _validated_source(cfg):
    root=Path(cfg['source_dir']);source=root/'R/CytoTRACE.R'
    if digest(source)!=OFFICIAL_SOURCE_SHA256 or 'Version: 0.3.1' not in (root/'DESCRIPTION').read_text():
        raise _SourceIntegrityError('Expected unmodified official CytoTRACE 0.3.1 source')
    return source


def check_runtime(cfg):
    _validated_source(cfg)
    executable,env,library=r_runtime(cfg)
    lib=str(library) if library.is_dir() else ''
    expression=(
        'lib <- commandArgs(trailingOnly=TRUE)[1L]; '
        'if (nzchar(lib) && dir.exists(lib)) { .libPaths(lib, include.site=FALSE) }; '
        'pkgs <- c("Matrix","HiClimR","ccaPP","nnls"); '
        'missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly=TRUE)]; '
        'if (length(missing)) stop(paste("Missing R packages:", paste(missing, collapse=", "))); '
        'cat(R.version.string)'
    )
    result=subprocess.run([executable,'--vanilla','-e',expression,lib],env=env,capture_output=True,text=True,timeout=60)
    if result.returncode:raise _RuntimeUnavailableError('CytoTRACE R dependency check failed: '+result.stdout+result.stderr)
    return {'Rscript':executable,'R':result.stdout,'source_sha256':OFFICIAL_SOURCE_SHA256}


def _score_parameters(cfg):
    return {'seed':int(cfg.get('seed',42)), 'enable_fast':bool(cfg.get('enable_fast',True)),
            'ncores':int(cfg.get('ncores',1)), 'subsample_size':int(cfg.get('subsample_size',1000))}


def compute_scores(counts,cells,genes,cfg,output=None):
    cells=list(map(str,cells));genes=list(map(str,genes));matrix=sparse.csr_matrix(counts)
    if matrix.shape!=(len(cells),len(genes)) or len(set(cells))!=len(cells) or len(set(genes))!=len(genes):
        raise ValueError('CytoTRACE needs unique aligned full gene/cell axes')
    if any('\n' in v or '\r' in v for v in cells+genes):raise ValueError('Invalid cell/gene ID')
    if np.any(~np.isfinite(matrix.data)) or np.any(matrix.data<0) or np.any(matrix.data!=np.floor(matrix.data)):
        raise ValueError('CytoTRACE requires complete raw nonnegative integer gene counts')
    sums=np.asarray(matrix.sum(1)).ravel()
    if np.any(sums<=0):raise ValueError('CytoTRACE input contains empty cell libraries')
    source=_validated_source(cfg)
    executable,env,library=r_runtime(cfg)
    runner=Path(__file__).with_name('cytotrace_runner.R')
    params=_score_parameters(cfg)
    with tempfile.TemporaryDirectory(prefix='splicefate_cytotrace_') as temp:
        folder=Path(temp)
        mmwrite(folder/'counts.mtx',matrix.T.astype(np.int64),field='integer')
        (folder/'cells.txt').write_text('\n'.join(cells)+'\n');(folder/'genes.txt').write_text('\n'.join(genes)+'\n')
        np.savetxt(folder/'cell_sums.txt',sums,fmt='%.17g')
        args=[executable,'--vanilla',str(runner),temp,str(source),str(library) if library.is_dir() else '',str(params['seed']),
              'TRUE' if params['enable_fast'] else 'FALSE',str(params['ncores']),str(params['subsample_size'])]
        result=subprocess.run(args,env=env,capture_output=True,text=True)
        if output:
            output=Path(output);output.mkdir(parents=True,exist_ok=True)
            (output/'official.log').write_text(result.stdout+result.stderr)
        if result.returncode:
            if result.returncode==20 or any(line.startswith('Missing R packages:')
                                            for stream in (result.stdout,result.stderr) for line in stream.splitlines()):
                raise _RuntimeUnavailableError('Official CytoTRACE R dependencies unavailable:\n'+result.stdout+result.stderr)
            raise RuntimeError('Official CytoTRACE failed:\n'+result.stdout[-1500:]+result.stderr[-4500:])
        scores=pd.read_csv(folder/'scores.tsv',sep='\t',dtype={'cell':str})
        if scores.cell.tolist()!=cells:raise ValueError('CytoTRACE changed cell axis')
        if not scores.cytotrace_qc.eq(scores.cytotrace_score.between(0,1)&np.isfinite(scores.cytotrace_score)).all():
            raise ValueError('CytoTRACE score/QC mismatch')
        runtime=(folder/'runtime.txt').read_text()
        if output:
            shutil.copy2(folder/'scores.tsv',output/'scores.tsv')
            (output/'runtime.txt').write_text(runtime)
    return scores,{'method':'official_CytoTRACE_0.3.1','source_sha256':digest(source),
                   'runner_sha256':digest(runner),'rscript':executable,'r_runtime':runtime,
                   'full_gene_count':len(genes),'cells':len(cells),'scored_cells':int(scores.cytotrace_qc.sum()),
                   'parameters':params,'batch_correction':False,'scope':'DPT_context_full_gene_counts'}


_COMPUTE_SCORES=compute_scores


def score_contexts(data,frame,graph,c):
    from .trajectory import trajectory_contexts
    cfg=c['trajectory']['cytotrace']
    _validated_source(cfg)
    cfg={**cfg,**_score_parameters(cfg)}
    if compute_scores is _COMPUTE_SCORES:
        check_runtime(cfg)
    scores=np.full(len(frame),np.nan);counts=np.full(len(frame),np.nan);qc=np.zeros(len(frame),bool)
    audit=[];root=Path(c['output'])/'cytotrace'
    genes=data['genes'].gene
    for number,(context,ix) in enumerate(trajectory_contexts(frame,graph,c)):
        if len(ix)<c['trajectory']['min_component_cells']:
            audit.append({'context':context,'cells':len(ix),'status':'insufficient_context_cells'});continue
        LOG.info('Official CytoTRACE %s: %d cells, %d full genes',context,len(ix),len(genes))
        context_counts=data['G'][ix];cells=frame.cell.iloc[ix];output=root/f'context_{number:03d}'
        try:
            result,meta=compute_scores(context_counts,cells,genes,cfg,output)
        except (_SourceIntegrityError,_RuntimeUnavailableError):
            raise
        except (RuntimeError,ValueError) as exc:
            LOG.warning('Official CytoTRACE failed in %s (%d cells): %s',context,len(ix),exc)
            audit.append({'context':context,'cells':len(ix),'status':'cytotrace_failed','error':str(exc)})
            continue
        scores[ix]=result.cytotrace_score;qc[ix]=result.cytotrace_qc;counts[ix]=result.cytotrace_detected_genes
        audit.append({'context':context,**meta,'status':'ok' if qc[ix].any() else 'no_finite_CytoTRACE_score'})
    frame['cytotrace_score']=scores;frame['cytotrace_qc']=qc;frame['cytotrace_detected_genes']=counts
    root.mkdir(parents=True,exist_ok=True)
    frame[['cell','cytotrace_score','cytotrace_qc','cytotrace_detected_genes']].to_csv(root/'scores.tsv',sep='\t',index=False)
    return {'method':'official_CytoTRACE_0.3.1','contexts':audit,
            'selection':'highest_finite_score_in_earliest_stage_per_DPT_context; ties_by_cell_ID',
            'all_cells_retained':True,'score_is_not_pseudotime':True}
