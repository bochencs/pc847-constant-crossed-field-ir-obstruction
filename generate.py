"""Generate moment polynomials from translations, with independent trace enumeration."""
import itertools as it, sympy as sy,numpy as np
from sympy.physics.matrices import mgamma
from functools import lru_cache
from sympy.printing.pycode import PythonCodePrinter
class Print(PythonCodePrinter):
 def _print_ImaginaryUnit(self,x):return '1j'
 def _print_Rational(self,x):return '(%d*unit/%d)'%(x.p,x.q)
pr=Print()
g=np.stack([np.array(mgamma(i)).astype(complex) for i in range(4)])
p=g[0];n=p-g[3];a=-g[1];N=n@a;I=np.eye(4)
basis=np.stack([I,n,p-n/2,-a,g[2]])
eta=np.array([1,-1,-1,-1])
s1,s2,s3,v,w,F=sy.symbols("a b c v w F")
ss=[s1,s2,s3]
def tr(kind):
 out={}
 for sel in it.product(range(2),repeat=4):
  if kind in ('A','Z') and sel[1]:continue
  tx=[N if i else I for i in sel]
  P=[basis@t for t in tx[:3]]
  ps=(I+p)/2
  if kind=='R' or kind=='X':
   val=np.einsum('ij,rjk,akl,slm,bmn,rno,cop,spq,qi,r,s->abc' if kind=='X' else 'ij,rjk,akl,slm,bmn,sno,cop,rpq,qi,r,s->abc',ps,g,*[P[0],g,P[1],g,P[2],g,tx[-1],eta,eta],optimize=True)
  else:
   val=np.einsum('ij,rjk,akl,blm,cmp,rpq,qi,r->abc',ps,g,*P,g,tx[-1],eta,optimize=True)
   if kind=='A':val[:,1:,:]=0
   else:val[:,0,:]*=-1
  for idx in zip(*np.nonzero(val)):
   assert val[idx].imag==0 and val[idx].real%1==0
   out.setdefault((idx,sel[-1]),[]).append(int(val[idx].real)*sy.prod(-F*s for s,b in zip(ss,sel) if b))
 return {k:sy.factor(sum(q)) for k,q in out.items() if sum(q)!=0}
def generate(kind,file):
 T=tr(kind)
 print(kind,len(T),flush=True)
 ct=kind in ('A','Z')
 C=sy.Matrix([[1,0],[1,1],[1,0 if kind=='R' else 1]]) if not ct else sy.Matrix([[1,0]]*3)
 if kind=='X':C[2,0]=0
 s=[s1,0 if ct else s2,s3]
 G=C.T*sy.diag(*s)*C+sy.diag(v,1 if ct else w)
 U=sy.expand(G.det())
 B=G.adjugate()/U
 J=sy.Matrix(3,4,lambda i,j:sy.Symbol('j%d%d'%(i,j+1)))
 D=C.T*sy.Matrix(s)
 x=B*(D-C.T*J[:,0]);q=sy.ones(3,1)-C*x
 y=0;H=0;L=sy.zeros(2,1)
 for i in range(3):
  H+=4*F*J[i,2]*y-4*F**2*J[i,0]*y**2
  y+=J[i,0]
  m=y-s[i]*q[i]/2
  L+=C[i,:].T*(2*F*s[i]*m-J[i,2])
  H-=4*F**2*s[i]*(1-q[i])*(m**2+s[i]**2*q[i]**2/12)
  y-=s[i]*q[i]
 W=C.T*J[:,3]
 H+=-(D.T*x)[0]-sum(J[:,0])-2*(q.T*J[:,1])[0]+(L.T*B*L)[0]+(W.T*B*W)[0]
 z={j:0 for j in J}
 @lru_cache(None)
 def deriv(E,ids):
  if not ids:return E
  return sy.diff(deriv(E,ids[:-1]),ids[-1])
 @lru_cache(None)
 def jet(ids):
  if not ids:return sy.Integer(1)
  j=ids[0];rest=ids[1:]
  return sum(sy.I*(sy.I/2)**(len(S)+1)*deriv(H,(j,)+S).xreplace(z)*jet(tuple(i for i in rest if i not in S)) for m in range(len(rest)+1) for S in it.combinations(rest,m))
 parts=[]
 for (idx,end),coef in T.items():
  ids=tuple(J[i,j-1] for i,j in enumerate(idx) if j)
  if end:
   val=-F*(y.xreplace(z)*jet(ids)+sy.I/2*sum(sy.diff(y,j)*jet(tuple(l for l in ids if l!=j)) for j in ids))
  else:val=jet(ids)
  parts.append(coef*val)
 progs,final=sy.cse([H.xreplace(z),U,sum(parts)],symbols=sy.numbered_symbols('t'),order='none')
 print('nodes',len(progs),flush=True)
 print('def '+kind+'(a,b,c,v,w,F,unit=1):',file=file)
 for name,expr in progs:print(' '+str(name)+'='+pr.doprint(expr),file=file)
 print(' return '+','.join(pr.doprint(f) for f in final),file=file,flush=True)
if __name__=='__main__':
 with open("moments.py","w") as file:
  for kind in 'AZRX':generate(kind,file)
