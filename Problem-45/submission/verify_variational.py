"""Independently reconstruct the rotated Hamiltonian and apply it to the saved state."""
import argparse
import ctypes
import hashlib
import json
import os
from pathlib import Path
from tempfile import TemporaryDirectory

for k in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[k]='1'
import numpy as np

RHF=-230.721819131
SHA='8ac25808d1cac9ab15edb79c4e69c6cd0aef585d412094541c7cf136d0886b3e'
N=108
M=N*(N+1)//2
P=ctypes.c_void_p

def triangle(i,j):
    a=np.maximum(i,j)
    return a*(a+1)//2+np.minimum(i,j)

def read_source(tmp, path):
    """Independent fixed-size string batches, with explicit FCIDUMP index cases."""
    h=np.zeros((N,N))
    g=np.memmap(tmp/'raw.bin',mode='w+',shape=(M*(M+1)//2,),dtype='d')
    ec=None
    digest=hashlib.sha256()
    with path.open('rb') as f:
        head=f.readline()
        assert b'NORB=108' in head and b'NELEC=30' in head and b'MS2=0' in head
        digest.update(head)
        while b'&END' not in head:
            head=f.readline()
            if not head: raise ValueError('incomplete FCIDUMP')
            digest.update(head)
        while True:
            lines=f.readlines(1<<20)
            if not lines: break
            block=b''.join(lines)
            digest.update(block)
            data=np.fromstring(block,sep=' ').reshape(-1,5)
            i,j,k,l=data[:,1:].astype(np.int64).T
            one=(j>0)&(k==0)
            h[i[one]-1,j[one]-1]=data[one,0]
            h[j[one]-1,i[one]-1]=data[one,0]
            two=l>0
            pi=triangle(i[two]-1,j[two]-1)
            pj=triangle(k[two]-1,l[two]-1)
            g[triangle(pi,pj)]=data[two,0]
            if (i==0).any(): ec,=data[i==0,0]
    assert digest.hexdigest()==SHA and ec is not None
    return h,g,float(ec)

def rotate_independent(g,u,tmp):
    # Transform each pair with an independent four-index contraction,
    # interchanging the two pair axes on disk between the two half transforms.
    i,j=np.tril_indices(N)
    index=triangle(np.arange(N)[:,None],np.arange(N)[None,:])
    intermediate=np.memmap(tmp/'half.bin',dtype='d',mode='w+',shape=(M,M))
    result=np.memmap(tmp/'rotated.bin',dtype='d',mode='w+',shape=g.shape)
    for half in range(2):
        for a in range(0,M,20):
            b=min(a+20,M)
            if half==0:
                rows=g[triangle(np.arange(a,b)[:,None],np.arange(M))]
            else:
                rows=intermediate[:,a:b].T
            full=rows[:,index]
            full=np.einsum('Pij,ib->Pbj',full,u,optimize=True)
            full=np.einsum('Pbj,jc->Pbc',full,u,optimize=True)
            vals=full[:,i,j]
            if half==0: intermediate[a:b]=vals
            else:
                for p in range(a,b):
                    start=p*(p+1)//2
                    result[start:start+p+1]=vals[p-a,:p+1]
    return result

def apply_hamiltonian(dets, coefficients, h, g, core, threads, dll):
    dll.verify.argtypes = [P, P, ctypes.c_int, P, P, ctypes.c_double, ctypes.c_int, P, P, P, P]
    dll.verify.restype = None
    hc = np.zeros_like(coefficients)
    dll.verify(dets.ctypes.data, coefficients.ctypes.data, len(hc), h.ctypes.data,
               g.ctypes.data, core, threads, hc.ctypes.data, None, None, None)
    return hc

def check_layout(dets,c):
    assert dets.dtype==np.uint64 and dets.shape==(len(c),4)
    assert 0<len(c)<=1000000 and c.dtype==np.float64
    assert np.all(np.isfinite(c)) and np.all(c!=0)
    assert np.all(dets[:,[1,3]]<(1<<44))
    counts=np.array([i.bit_count() for i in range(256)],dtype=np.uint8)
    for side in (dets[:,:2],dets[:,2:]):
        for batch in np.array_split(side,1+len(side)//20000):
            assert np.all(counts[np.ascontiguousarray(batch).view('u1')].sum(axis=1)==15)
    assert len(np.unique(dets.view('V32')))==len(c)
    return float(c@c)

def main():
    if not __debug__:
        raise RuntimeError('Run without -O so all certificate checks are active.')
    parser=argparse.ArgumentParser()
    parser.add_argument('wavefunction')
    parser.add_argument('--orbitals',default='orbitals.npy')
    parser.add_argument('--fcidump', type=Path, default=Path('FCIDUMP_optSHCIorbs'))
    parser.add_argument('--library', required=True, type=Path)
    parser.add_argument('--threads', type=int, default=4)
    parser.add_argument('--dll-directory', type=Path, help='Windows OpenMP runtime directory')
    args=parser.parse_args()
    if args.dll_directory:
        runtime = os.add_dll_directory(str(args.dll_directory.resolve()))
    dll = ctypes.CDLL(str(args.library.resolve()))
    wf=np.load(args.wavefunction,allow_pickle=False)
    d=np.ascontiguousarray(wf['dets'])
    c=np.ascontiguousarray(wf['c'])
    norm=check_layout(d,c)
    assert np.isfinite(norm) and norm>0
    u=np.load(args.orbitals,allow_pickle=False)
    assert u.shape==(N,N) and np.isrealobj(u) and np.isfinite(u).all()
    defect=u.T@u-np.eye(N)
    orth=float(abs(defect).max())
    orth_spectral=float(np.linalg.norm(defect,2))
    assert orth<1e-14 and orth_spectral<1e-14
    with TemporaryDirectory() as scratch:
        tmp=Path(scratch)
        h,g,core=read_source(tmp,args.fcidump)
        if not np.array_equal(u,np.eye(N)):
            h=np.ascontiguousarray(u.T@h@u)
            g=rotate_independent(g,u,tmp)
        hc = apply_hamiltonian(d,c,h,g,core,args.threads,dll)
        energy = float(c@hc/norm)
        residual = float(np.linalg.norm(hc-energy*c)/np.sqrt(norm))
        del g
    assert abs(norm-1)<1e-12 and abs(energy-float(wf['energy']))<2e-9 and residual<1e-7
    print(json.dumps(dict(dets=len(c), duplicates=0, norm2=norm, energy=energy,
                          corr_mEh=(energy-RHF)*1000, projected_residual=residual,
                          orth_spectral=orth_spectral, FCIDUMP_SHA256=SHA), indent=2))

if __name__ == '__main__':
    main()
