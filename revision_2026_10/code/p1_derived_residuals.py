"""Residual naive - IV*h (h = naive/(naive/h), P1 Table 3 values) and IV minus cross-block forward gain (P1 Table 2)."""
import csv
T3 = {"Sc -> Sk": (0.649, 0.775, 0.877), "Sc -> Sp": (0.715, 0.804, 0.829), "Sc -> Su": (0.788, 0.909, 0.870),
      "Sk -> Su": (0.709, 0.753, 0.874), "Sp -> Sk": (0.932, 0.992, 1.091), "Sp -> Su": (0.885, 0.929, 0.985)}
X = {r["target"]: float(r["fwd"]) for r in csv.DictReader(open("out/p1_table1_onescale.tsv"), delimiter="\t")}
with open("out/p1_derived_residuals.tsv", "w") as f:
    f.write("target\tresidual\tiv_minus_crossblock\n")
    for k, (nv, nh, iv) in T3.items():
        f.write(f"{k}\t{nv - iv * nv / nh:.6f}\t{iv - X[k]:.6f}\n")
print(open("out/p1_derived_residuals.tsv").read())
