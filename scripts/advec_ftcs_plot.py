import csv
import matplotlib.pyplot as plt

x, T_num, T_exact = [], [], []
with open("advec_ftcs.result.csv") as f:
    for row in csv.DictReader(f):
        x.append(float(row["X"]))
        T_num.append(float(row["T_num"]))
        T_exact.append(float(row["T_exact"]))

plt.plot(x, T_num, "-", label="exact")
plt.plot(x, T_exact, "o", markersize=3, label="numerical")
plt.xlabel("x")
plt.ylabel("T")
plt.legend()
plt.savefig("advec_ftcs_result.png", dpi=150)
plt.show()