import os, numpy as np
M="/private/tmp/claude-501/-Users-paulcrichton-Chirally-Chirally/08ec063a-dd82-4397-b2ab-5bed27f8cccf/scratchpad/m4react"
def frames(fn):
    L=open(fn).read().split("\n"); n=int(L[0]); out=[]; i=0
    while i+n+2<=len(L) and L[i].strip():
        out.append((L[i+1],[l.split()[:4] for l in L[i+2:i+2+n]])); i+=n+2
    return out
def write(fn,rows,c=""):
    with open(fn,"w") as f:
        f.write(f"{len(rows)}\n{c}\n"+"".join(f"{r[0]} {r[1]} {r[2]} {r[3]}\n" for r in rows))
def d(rows,i,j): return float(np.linalg.norm(np.array(rows[i][1:4],float)-np.array(rows[j][1:4],float)))
jobs={}
F=frames(f"{M}/traj/all/thia_michael_steered_alpb_water_seed21.xyz"); jobs["thiol"]=(F[0][1],F[-1][1],-1,1,True)
F=frames(f"{M}/traj/all/diels_alder_steered_seed21.xyz"); jobs["da"]=(F[0][1],F[-1][1],0,1,False)
F=frames(f"{M}/traj/all/hoo_pentadiene_steered_seed21.xyz")
# atom indices: pentadiene first (13 atoms), then HOO; find the transferred H = the one closest to Ot at the end
Ot=13; last=F[-1][1]
H=min((i for i in range(13) if last[i][0]=="H"), key=lambda i:d(last,Ot,i))
pick=next(fr for _,fr in F if d(fr,Ot,H)<1.0 and d(fr,0,H)>2.4)
jobs["hoo"]=(F[0][1],pick,0,2,False)
start=[l.split()[:4] for l in open(f"{M}/results/geoms/start_ester_pair.xyz").read().split("\n")[2:15]]
TI=[l.split()[:4] for l in open(f"{M}/results/geoms/TI_opt_alpb.xyz").read().split("\n")[2:15]]
# bring OH- to 3.2 A from the carbonyl C for the reactant complex
s=np.array([r[1:4] for r in start],float); v=s[11]-s[0]; sh=v/np.linalg.norm(v)*(np.linalg.norm(v)-3.2)
for k in (11,12): s[k]-=sh
jobs["ester"]=([[start[i][0],*map(str,s[i])] for i in range(13)],TI,-1,1,True)
for name,(R,P,q,mult,solv) in jobs.items():
    os.makedirs(name,exist_ok=True)
    write(f"{name}/react.xyz",R); write(f"{name}/prod.xyz",P)
    cp=" CPCM(water)" if solv else ""
    open(f"{name}/neb.inp","w").write(f"""! r2SCAN-3c NEB-TS Freq TightSCF{cp}
%pal nprocs 4 end
%maxcore 2000
%neb
  NEB_End_XYZFile "prod.xyz"
  PreOpt_Ends true
  Nimages 10
end
* xyzfile {q} {mult} react.xyz
""")
    print(name, len(R), "atoms, charge", q, "mult", mult, "solvent", solv)
