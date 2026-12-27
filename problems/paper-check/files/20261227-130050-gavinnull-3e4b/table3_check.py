# Recompute Table 3 (Lu et al. 2021, JMSE 9(4):367) seven-model statistics, values transcribed from the MDPI HTML.
sst = {  # 2010, 2030, 2060, 2090 (modified)
 "ACCESS1.3":[17.83,18.53,20.78,20.99], "CCSM4":[18.07,18.20,19.57,19.41],
 "FIO-ESM":[18.40,18.36,18.00,18.41], "CESM1-CAM5":[18.11,18.50,19.61,19.78],
 "CMCC-CMS":[18.42,19.21,20.09,20.04], "NorESM1-ME":[18.10,17.75,19.32,19.24],
 "MPI-ESM-MR":[18.09,18.68,19.78,19.65]}
chg2090 = {"ACCESS1.3":3.16,"CCSM4":1.34,"FIO-ESM":0.02,"CESM1-CAM5":1.67,"CMCC-CMS":1.62,"NorESM1-ME":1.14,"MPI-ESM-MR":1.55}
n=len(sst)
for k,v in sst.items(): print(f"{k:11s} 2090-2010 from SST rows = {v[3]-v[0]:+.2f}  (table change row {chg2090[k]:+.2f})")
means=[sum(v[i] for v in sst.values())/n for i in range(4)]
print("mean SST 2010,2030,2060,2090 =", [round(m,3) for m in means], " (table Average: 18.10 18.42 19.56 19.61)")
print("mean(2090)-mean(2010) = %.3f" % (means[3]-means[0]))
print("mean of 2090-2010 change column = %.3f  (table Average 1.51)" % (sum(chg2090.values())/n))
vals=sorted(chg2090.values()); print("median = %.2f, min = %.2f, max = %.2f" % (vals[3], vals[0], vals[-1]))
print("models with 2090-2010 change within inclusive +-0.05 of 1.5 (1.45-1.55):", [k for k,v in chg2090.items() if 1.45<=v<1.55+1e-9])
from decimal import Decimal, ROUND_HALF_UP
print("changes rounded half-up to 0.1:", {k: str(Decimal(str(v)).quantize(Decimal("0.1"), ROUND_HALF_UP)) for k,v in chg2090.items()})

# --- secondary checks (values transcribed from Lu et al. 2021 HTML) ---
import statistics as st
v=list(chg2090.values())
print("std of 2090-2010 change: sample %.3f, population %.3f" % (st.stdev(v), st.pstdev(v)))
t2={"ACCESS1.3":[0.67,1.49,2.42,0.61,0.62],"CCSM4":[0.33,0.77,0.14,1.51,0.72],"FIO-ESM":[0.79,0.17,-0.12,1.67,1.44],
 "CESM1-CAM5":[0.28,0.85,0.64,1.55,1.05],"CMCC-CMS":[0.40,-0.50,-0.66,1.61,1.17],"NorESM1-ME":[0.52,-0.40,-0.05,1.80,0.75],
 "MPI-ESM-MR":[0.15,-0.96,0.81,1.67,0.72]}
print("Table 2 mean errors (annual,spr,sum,aut,win):",[round(sum(r[i] for r in t2.values())/7,3) for i in range(5)]," table Average: 0.26 -0.71 -0.70 1.52 0.94")
a1={"ACCESS1.3":[16.18,16.89,19.14,19.35],"MPI-ESM-MR":[18.51,19.10,20.19,20.06]}
for k in a1: print(k,"Table3 - TableA1 offsets:",[round(sst[k][i]-a1[k][i],2) for i in range(4)],"; Table 2 annual error:",t2[k][0])
mpi4=[16.66,25.71,18.73,11.26, 17.36,26.88,18.41,12.06, 19.17,27.12,19.71,13.10, 18.27,27.76,19.76,12.88]
mpiA2=[14.06,23.53,23.25,13.20, 14.76,24.70,22.92,14.00, 16.57,24.94,24.23,15.04, 15.67,25.48,24.27,14.82]
print("MPI 2090-2010 seasonal, Table 4:",[round(mpi4[12+i]-mpi4[i],2) for i in range(4)],"table: 1.61 1.95 1.03 1.62")
print("MPI 2090-2010 seasonal, Table A2:",[round(mpiA2[12+i]-mpiA2[i],2) for i in range(4)])
print("MPI summer correction (Table4 - A2) 2010/2030/2060/2090:",[round(mpi4[4*j+1]-mpiA2[4*j+1],2) for j in range(4)])
acc=[12.55,24.86,20.28,13.00, 12.89,19.43,21.14,14.09, 15.81,22.33,23.25,15.16, 15.13,22.54,24.15,15.57]
print("A2 ACCESS summer diffs vs 2010:",[round(acc[4*j+1]-acc[1],2) for j in (1,2,3)],"table: 0.52 3.41 3.63; 2010 4-season mean %.2f vs A1 16.18" % (sum(acc[:4])/4))
nor=[16.91,27.36,19.52,12.13]; print("A2 NorESM 2090 4-season mean %.2f vs A1 20.61" % (sum(nor)/4))
print("rates MPI (Table 3): %.4f (/21), %.4f (/31); Average row first cell 0.32/21 = %.4f vs 0.014" % (0.59/21,(1.68-0.59)/31,0.32/21))
