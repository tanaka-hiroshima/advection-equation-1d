import csv
import matplotlib.pyplot as plt
import numpy 

N, dx, err_upwind, err_lw = [], [], [], []
with open("convergence_advec.csv") as c:
    for row in csv.DictReader(c):
        N.append(int(row["N"]))
        dx.append(float(row["dx"]))
        err_upwind.append(float(row["err_upwind"]))
        err_lw.append(float(row["err_lw"]))

dx_arr = numpy.array(dx) #読み込みが終わってから作る

#両対数グラフで結果を書く
plt.loglog(dx, err_upwind, "o-", label="upwind")
plt.loglog(dx, err_lw, "s-", label="Lax-Wendroff")

#参考線(傾き1と傾き2)
ref1 = err_upwind[0] * (dx_arr / dx_arr[0])**1
ref2 = err_lw[0] * (dx_arr / dx_arr[0])**2
plt.loglog(dx_arr, ref1, "--", label="slope 1")
plt.loglog(dx_arr, ref2, ":", label="slope 2")

#仕上げと保存
plt.xlabel("dx")
plt.ylabel("max error")
plt.legend()
plt.savefig("convergence_advec.png", dpi=150)
plt.show()