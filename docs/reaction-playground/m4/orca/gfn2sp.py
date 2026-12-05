import numpy as np
from tblite.interface import Calculator
Z={"H":1,"C":6,"O":8,"S":16}
J={"thiol":(-1,1,True),"hoo":(0,2,False),"da":(0,1,False),"ester":(-1,1,True)}
B=0.5291772105638411; H2K=627.509
for r,(q,m,solv) in J.items():
    E={}
    for k in ["R","CI","TS","P"]:
        try: L=open(f"sp/{r}/{k}.xyz").read().split("\n")
        except FileNotFoundError: continue
        n=int(L[0]); rows=[l.split() for l in L[2:2+n]]
        num=np.array([Z[x[0]] for x in rows]); pos=np.array([[float(v) for v in x[1:4]] for x in rows])/B
        c=Calculator("GFN2-xTB",num,pos,charge=float(q),uhf=m-1); c.set("verbosity",0)
        if solv: c.add("alpb-solvation","water")
        E[k]=c.singlepoint().get("energy")
    print(r, {k:round((v-E["R"])*H2K,1) for k,v in E.items()}, "(GFN2-xTB at r2SCAN-3c geometries, kcal/mol vs R)")
