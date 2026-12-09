"""Event-addressable relational artifacts and memory-mapped numerical arrays."""
from __future__ import annotations

from collections.abc import Mapping
from contextlib import contextmanager, suppress
import json
import os
from pathlib import Path
import shutil
import struct
import tempfile
from threading import RLock
from weakref import WeakValueDictionary
import zipfile

import duckdb
import numpy as np
from scipy import sparse

from .io import dump


_prior_readers=WeakValueDictionary()
_prior_fork_lock=RLock()


def _close_prior_readers_before_fork():
    # Closing an inherited DuckDB connection in the child can crash the interpreter.
    _prior_fork_lock.acquire()
    for reader in list(_prior_readers.values()):
        reader.close()


def _release_prior_fork_lock_in_parent():
    _prior_fork_lock.release()


def _reset_prior_readers_in_child():
    global _prior_fork_lock
    _prior_fork_lock=RLock()
    for reader in list(_prior_readers.values()):
        reader._conn=reader._conn_pid=None
        reader._lock,reader._lock_pid=RLock(),os.getpid()


if hasattr(os,'register_at_fork'):
    os.register_at_fork(before=_close_prior_readers_before_fork,
                        after_in_parent=_release_prior_fork_lock_in_parent,
                        after_in_child=_reset_prior_readers_in_child)


def compact_candidate(row):
    return {key: row[key] for key in ('factor_id','gene_id','symbol','route','priority',
        'anchor_count','path_count','partner_ids','WT_response_score','selection_rank',
        'WT_network_weight','selection_score','fit_gain','oob_fit_gain','stability') if key in row}


class PriorEvents(Mapping):
    """One event at a time through a process-local read-only connection."""
    def __init__(self, path):
        self.path = str(path)
        self._conn = self._conn_pid = None
        self._lock,self._lock_pid=RLock(),os.getpid()
        with self._reader() as db:
            self.keys_ = [str(r[0]) for r in db.execute('SELECT DISTINCT event_index FROM prior_data.event_candidates ORDER BY event_index').fetchall()]

        self.keyset=set(self.keys_)

    def __contains__(self,event):return str(event) in self.keyset
    def __iter__(self): return iter(self.keys_)
    def __len__(self): return len(self.keys_)
    def _event_index(self,event):
        try:
            index=int(event)
        except (TypeError,ValueError,OverflowError):
            raise KeyError(str(event)) from None
        if str(event) not in self.keyset:raise KeyError(str(event))
        return index

    @contextmanager
    def _reader(self):
        pid=os.getpid()
        with _prior_fork_lock,self._process_lock():
            if self._conn_pid!=pid:
                self.close()
                self._conn=duckdb.connect(config={'threads':1})
                self._conn_pid=pid
                _prior_readers[id(self)]=self
            # Release the read-only attachment after each query while retaining the session.
            path=self.path.replace("'","''")
            db=self._conn
            db.execute(f"ATTACH '{path}' AS prior_data (READ_ONLY)")
            try:yield db
            finally:db.execute('DETACH prior_data')

    def _process_lock(self):
        pid=os.getpid()
        if self._lock_pid!=pid:
            self._lock,self._lock_pid=RLock(),pid
        return self._lock

    def close(self):
        with _prior_fork_lock,self._process_lock():
            conn=self._conn
            self._conn=self._conn_pid=None
            if conn is not None:
                conn.close()

    def __del__(self):
        try:self.close()
        except Exception:pass

    def __getstate__(self):
        return {k:v for k,v in vars(self).items() if k not in ('_conn','_conn_pid','_lock','_lock_pid')}

    def __setstate__(self,state):
        vars(self).update(state)
        self._conn=self._conn_pid=None
        self._lock,self._lock_pid=RLock(),os.getpid()

    def __getitem__(self, event):
        index=self._event_index(event)
        with self._reader() as db:
            return self._candidates(db,index,event)

    @staticmethod
    def _candidates(db,index,event):
        rows=db.execute('''SELECT factor_id,gene_id,symbol,route,priority,anchor_count,partner_ids_json,path_count
            FROM prior_data.event_candidates WHERE event_index=? ORDER BY factor_id''',[index]).fetchall()
        if not rows:raise KeyError(str(event))
        return [dict(zip(['factor_id','gene_id','symbol','route','priority','anchor_count','partner_ids','path_count'],
                         (*r[:6],json.loads(r[6]),r[7]))) for r in rows]

    def evidence(self,event,factor):
        index=self._event_index(event)
        with self._reader() as db:
            candidate=next((r for r in self._candidates(db,index,event) if r['factor_id']==factor),None)
            if candidate is None:raise KeyError((str(event),str(factor)))
            anchor=db.execute('SELECT anchors_json FROM prior_data.event_anchors WHERE event_index=? AND factor_id=?',[index,factor]).fetchone()
            paths=[]
            for partner in candidate['partner_ids']:
                a,b=sorted([factor,partner])
                evidence=db.execute('SELECT evidence_json FROM prior_data.pair_evidence WHERE factor_a=? AND factor_b=?',[a,b]).fetchone()
                count=db.execute('SELECT anchor_count FROM prior_data.event_anchors WHERE event_index=? AND factor_id=?',[index,partner]).fetchone()
                paths.append({'partner_factor_id':partner,'anchor_factor_id':partner,
                    'relation_evidence':json.loads(evidence[0]),'anchor_count':count[0], 'not_recipient_motif':True})
        return {**candidate,'anchors':json.loads(anchor[0]) if anchor else [],'paths':paths}


def save_priors(root, prior):
    root=Path(root);path=root/'priors.duckdb'
    db=duckdb.connect(str(path))
    try:
        db.execute('CREATE OR REPLACE TABLE pair_evidence(pair_id INTEGER,factor_a VARCHAR,factor_b VARCHAR,max_rank DOUBLE,evidence_json VARCHAR)')
        db.execute('CREATE OR REPLACE TABLE event_anchors(event_index INTEGER,factor_id VARCHAR,anchor_count INTEGER,has_clip BOOLEAN,anchors_json VARCHAR)')
        db.execute('CREATE OR REPLACE TABLE event_candidates(event_index INTEGER,factor_id VARCHAR,gene_id VARCHAR,symbol VARCHAR,route VARCHAR,priority INTEGER,anchor_count INTEGER,partner_ids_json VARCHAR,path_count INTEGER)')
        import pandas as pd
        def insert(table,rows):
            if not rows:return
            cols=[r[0] for r in db.execute('DESCRIBE '+table).fetchall()]
            batch=pd.DataFrame(rows,columns=cols);db.register('prior_batch',batch)
            db.execute('INSERT INTO '+table+' SELECT * FROM prior_batch');db.unregister('prior_batch')
        insert('pair_evidence',[(i,*p['members'],max((e['rank'] for e in p.get('evidence',[])),default=0),json.dumps(p.get('evidence',[]))) for i,p in enumerate(prior['pairs'])])
        rows=[];anchors=[]
        for event,candidates in prior['events'].items():
            for r in candidates:
                a=r.get('anchors',[]);partners=sorted({p['partner_factor_id'] for p in r.get('paths',[])})
                rows.append((int(event),r['factor_id'],r.get('gene_id'),r.get('symbol',r['factor_id']),r.get('route'),r.get('priority',0),len(a),json.dumps(partners),len(r.get('paths',[]))))
                if a:anchors.append((int(event),r['factor_id'],len(a),any(x['type']=='CLIP' for x in a),json.dumps(a)))
            if len(rows)>=50000:
                insert('event_candidates',rows);insert('event_anchors',anchors);rows=[];anchors=[]
        insert('event_candidates',rows);insert('event_anchors',anchors)
        db.execute('CREATE INDEX IF NOT EXISTS candidates_event ON event_candidates(event_index)')
        db.execute('CREATE INDEX IF NOT EXISTS anchors_event ON event_anchors(event_index,factor_id)')
        db.execute('CHECKPOINT')
    finally:db.close()
    dump(root/'priors_meta.json',{k:v for k,v in prior.items() if k not in ('events','pairs')})


def load_priors(root):
    root=Path(root);prior=json.loads((root/'priors_meta.json').read_text())
    prior['events']=PriorEvents(root/'priors.duckdb')
    with duckdb.connect(str(root/'priors.duckdb'),read_only=True,config={'threads':1}) as db:
        prior['pairs']=[{'members':[a,b],'max_rank':rank} for a,b,rank in db.execute('SELECT factor_a,factor_b,max_rank FROM pair_evidence').fetchall()]
    return prior


def mmap_npz(path, name):
    """Map a ZIP_STORED .npy member without decompressing/copying the archive."""
    with zipfile.ZipFile(path) as archive:
        info=archive.getinfo(name+'.npy')
        if info.compress_type!=zipfile.ZIP_STORED:raise ValueError('Model arrays must use uncompressed NPZ')
        with open(path,'rb') as f:
            f.seek(info.header_offset+26);n,e=struct.unpack('<HH',f.read(4))
            f.seek(info.header_offset+30+n+e)
            version=np.lib.format.read_magic(f)
            reader=np.lib.format.read_array_header_1_0 if version==(1,0) else np.lib.format.read_array_header_2_0
            shape,fortran,dtype=reader(f)
            offset=f.tell()
    if not np.prod(shape):return np.empty(shape,dtype=dtype)
    return np.memmap(path,mode='r',dtype=dtype,offset=offset,shape=shape,order='F' if fortran else 'C')


@contextmanager
def _model_files_lock(root,exclusive=False):
    import fcntl
    fd=os.open(root,os.O_RDONLY)
    try:
        fcntl.flock(fd,fcntl.LOCK_EX if exclusive else fcntl.LOCK_SH)
        yield
    finally:
        os.close(fd)


class ModelWriter:
    """Stage fitted events in batches and publish a validated pair of artifacts."""
    BATCH_SIZE=500

    def __init__(self,root):
        self.root=Path(root);self.root.mkdir(parents=True,exist_ok=True)
        self._stage=Path(tempfile.mkdtemp(prefix='.models_stage_',dir=self.root))
        self.db=self.wt=self.support=None
        self.wsize=0;self.ssize=0
        self.pending=0;self.finished=False;self._failed=False;self._closed=False
        try:
            self.db=duckdb.connect(str(self._stage/'models.duckdb'))
            self.db.execute('CREATE TABLE models(event_index INTEGER PRIMARY KEY,metadata_json VARCHAR,wt_offset BIGINT,wt_rows INTEGER,wt_cols INTEGER,support_offset BIGINT,support_rows INTEGER,support_cols INTEGER)')
            self.wt=(self._stage/'.wt.bin').open('wb')
            self.support=(self._stage/'.support.bin').open('wb')
        except BaseException:
            self.close()
            raise

    def _check_open(self):
        if self._failed:raise RuntimeError('ModelWriter has failed')
        if self._closed:raise RuntimeError('ModelWriter is closed')

    def append(self,e,model):
        self._check_open()
        try:
            m=dict(model);wt=np.asarray(m.pop('WT_prediction',[]),dtype=np.float64)
            sup=dict(m.get('support',{}));ref=np.asarray(sup.pop('reference_inputs',[]),dtype=np.float64)
            if 'support' in m:m['support']=sup
            m.pop('observed_denominators',None)
            m['candidates']=[compact_candidate(r) for r in m.get('candidates',[])]
            if wt.ndim!=2:wt=np.empty((0,0))
            if ref.ndim!=2:ref=np.empty((0,0))
            row=[int(e),json.dumps(m,allow_nan=False),self.wsize,*wt.shape,self.ssize,*ref.shape]
            if not self.pending:self.db.execute('BEGIN TRANSACTION')
            self.db.execute('INSERT INTO models VALUES (?,?,?,?,?,?,?,?)',row)
            wt.tofile(self.wt);ref.tofile(self.support);self.wsize+=wt.size;self.ssize+=ref.size
            self.pending+=1
            if self.pending>=self.BATCH_SIZE:
                self.db.execute('COMMIT');self.pending=0
        except BaseException:
            self._failed=True
            with suppress(duckdb.Error):
                self.db.execute('ROLLBACK')
            self.close()
            raise

    def _publish(self):
        artifacts=('models.duckdb','model_arrays.npz')
        wal='models.duckdb.wal'
        backups={}
        for name in (*artifacts,wal):
            current=self.root/name
            if current.exists():
                backup=self._stage/('previous_'+name)
                os.link(current,backup)
                backups[name]=backup
        replaced=[]
        try:
            if wal in backups:
                (self.root/wal).unlink()
                replaced.append(wal)
            for name in artifacts:
                os.replace(self._stage/name,self.root/name)
                replaced.append(name)
        except BaseException as exc:
            for name in reversed(replaced):
                try:
                    if name in backups:os.replace(backups[name],self.root/name)
                    else:(self.root/name).unlink(missing_ok=True)
                except Exception as rollback_error:
                    exc.add_note(f'Could not restore {name}: {rollback_error}')
            raise

    def finish(self):
        self._check_open()
        try:
            if self.pending:
                self.db.execute('COMMIT');self.pending=0
            self.wt.close();self.support.close();self.db.execute('CHECKPOINT');self.db.close()
            wt=np.memmap(self._stage/'.wt.bin',mode='r',dtype='float64',shape=(self.wsize,)) if self.wsize else np.empty(0)
            ref=np.memmap(self._stage/'.support.bin',mode='r',dtype='float64',shape=(self.ssize,)) if self.ssize else np.empty(0)
            np.savez(self._stage/'model_arrays.npz',wt=wt,support=ref)
            del wt,ref
            result=ModelStore(self._stage)
            if result.wt.size!=self.wsize or result.support.size!=self.ssize:
                raise ValueError('Staged model array sizes differ from the written arrays')
            with _model_files_lock(self.root,exclusive=True):
                self._publish()
            result.root=self.root
            self.finished=True
            return result
        except BaseException:
            self._failed=True
            raise
        finally:
            self.close()

    def close(self):
        self._closed=True
        for resource in (self.wt,self.support,self.db):
            if resource is not None:
                with suppress(OSError,duckdb.Error):resource.close()
        shutil.rmtree(self._stage,ignore_errors=True)


class ModelStore(Mapping):
    def __init__(self,root,data=None):
        self.root=Path(root);self.data=data
        with _model_files_lock(self.root):
            self.wt=mmap_npz(self.root/'model_arrays.npz','wt')
            self.support=mmap_npz(self.root/'model_arrays.npz','support')
            with duckdb.connect(str(self.root/'models.duckdb'),read_only=True) as db:
                self.rows={str(r[0]):r[1:] for r in db.execute('SELECT * FROM models ORDER BY event_index').fetchall()}

    def __iter__(self):return iter(self.rows)
    def __len__(self):return len(self.rows)
    def __getitem__(self,e):
        raw,wo,wr,wc,so,sr,sc=self.rows[str(e)];m=json.loads(raw)
        if wr:
            m['WT_prediction']=self.wt[wo:wo+wr*wc].reshape(wr,wc)
        if 'support' in m:
            m['support']['reference_inputs']=self.support[so:so+sr*sc].reshape(sr,sc)
        if self.data is not None:
            i=int(e);m['observed_denominators']=np.asarray(self.data['C'][:,self.data['offsets'][i]:self.data['offsets'][i+1]].sum(1)).ravel()
        return m


def save_structures(root,structures,n_cells):
    meta={};matrices=[];offset=0
    for gene,s in structures.items():
        m=dict(s);counts=sparse.csr_matrix(m.pop('counts'))
        m['column_start']=offset;m['column_end']=offset+counts.shape[1]
        offset+=counts.shape[1];matrices.append(counts);meta[gene]=m
    matrix=sparse.hstack(matrices,format='csr') if matrices else sparse.csr_matrix((n_cells,0))
    sparse.save_npz(Path(root)/'structure_counts.npz',matrix)
    dump(Path(root)/'structures_meta.json',meta)


class StructureStore(Mapping):
    def __init__(self,root):
        root=Path(root);self.meta=json.loads((root/'structures_meta.json').read_text())
        self.counts=sparse.load_npz(root/'structure_counts.npz').tocsc()
    def __len__(self):return len(self.meta)
    def __iter__(self):return iter(self.meta)
    def __getitem__(self,gene):
        m=dict(self.meta[gene]);m['counts']=self.counts[:,m['column_start']:m['column_end']].toarray()
        return m
