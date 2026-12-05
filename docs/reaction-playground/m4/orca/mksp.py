import os
J={"thiol":(-1,1,True,6,None),"hoo":(0,2,False,7,None),"da":(0,1,False,5,"neb.xyz"),"ester":(-1,1,True,9,"neb.xyz")}
def frames(fn):
    L=open(fn).read().split("\n"); out=[]; i=0
    while i<len(L) and L[i].strip():
        n=int(L[i]); out.append(L[i+2:i+2+n]); i+=n+2
    return out
for r,(q,m,solv,ci,ts) in J.items():
    F=frames(f"{r}/neb_MEP_trj.xyz")
    pts={"R":F[0],"CI":frames(f"{r}/neb_NEB-CI_converged.xyz")[0],"P":F[-1]}
    if ts: pts["TS"]=frames(f"{r}/{ts}")[-1]
    os.makedirs(f"sp/{r}",exist_ok=True)
    for k,g in pts.items():
        open(f"sp/{r}/{k}.xyz","w").write(f"{len(g)}\n{r} {k}\n"+"\n".join(g)+"\n")
        cp=" CPCM(water)" if solv else ""
        uks=" UKS" if m==2 else ""
        open(f"sp/{r}/{k}.inp","w").write(f"! wB97M-V def2-TZVP def2/J RIJCOSX TightSCF{uks}{cp}\n%pal nprocs 4 end\n%maxcore 2500\n* xyzfile {q} {m} {k}.xyz\n")
    print(r,len(F),"images; points",list(pts))
