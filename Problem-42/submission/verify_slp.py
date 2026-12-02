"""Strict scalar SSA reader. No eval, implicit signed literals, or fused instructions."""
import argparse,re
from collections import Counter,defaultdict
from operator import add,sub,mul,truediv,neg
from pathlib import Path

ops={'+':add,'-':sub,'*':mul,'/':truediv,'neg':neg}
class Program:
    def __init__(self,path,n):
        allowed={f'p{i}{u}' for i in range(n) for u in 'exyz'}
        allowed|={f'l{i}{j}{u}' for i in range(n) for j in range(2) for u in 'ri'}
        self.inputs=None
        self.code=[]
        self.output=None
        self.counts=defaultdict(Counter)
        self.constants={}
        names={}
        phase='main'
        for line_no,line in enumerate(Path(path).read_text().splitlines(),1):
            w=line.split()
            if not w: continue
            if w[0]=='#':
                if w[1:2]==['phase']:phase=' '.join(w[2:])
                continue
            def fail():raise ValueError(f'{path}:{line_no}: {line}')
            if self.output is not None:fail()
            if self.inputs is None:
                if w[0]!='inputs' or not w[1:] or len(set(w[1:]))!=len(w[1:]) or not set(w[1:])<=allowed:fail()
                self.inputs=w[1:]
                names.update((v,i) for i,v in enumerate(self.inputs))
                continue
            def ref(s):
                if re.fullmatch(r'0|[1-9][0-9]*',s):
                    k=-int(s)-1
                    self.constants[k]=int(s)
                    return k
                if s not in names:fail()
                return names[s]
            if len(w)==2 and w[0]=='return':
                self.output=ref(w[1])
                continue
            if len(w) not in (4,5) or w[1]!='=' or not re.fullmatch(r't[0-9]+',w[0]) or w[0] in names:fail()
            if len(w)==4:
                if w[2]!='-':fail()
                op='neg'
                args=(ref(w[3]),)
            else:
                if w[3] not in ('+','-','*','/'):fail()
                op=w[3]
                args=(ref(w[2]),ref(w[4]))
            self.code.append((op,args))
            names[w[0]]=len(names)
            self.counts[phase][op]+=1
        if self.output is None:raise ValueError('missing output')

    def run(self,inputs,cast,prime=None):
        v=[inputs[i] for i in self.inputs]
        c={i:cast(x) for i,x in self.constants.items()}
        for op,ids in self.code:
            a=v[ids[0]] if ids[0]>=0 else c[ids[0]]
            if op=='neg':y=-a
            else:
                b=v[ids[1]] if ids[1]>=0 else c[ids[1]]
                y=a*pow(b,-1,prime) if prime and op=='/' else ops[op](a,b)
            v.append(y%prime if prime else y)
        return v[self.output] if self.output>=0 else c[self.output]

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('file',nargs='+')
    parser.add_argument('--check',type=int,metavar='POINTS')
    args=parser.parse_args()
    for file in args.file:
        n=5 if '5g' in file else 6
        p=Program(file,n)
        print(file,len(p.code),{k:dict(v) for k,v in p.counts.items()})
    if args.check:
        from campaign import run
        run(args.check,args.file)

