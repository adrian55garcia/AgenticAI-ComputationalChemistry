"""36-node 5-CV guess for R->INT and the closest final structure of the 7-CV run for every node."""
import numpy as np, sys
R, OUT, NNEW, NLAST = sys.argv[1], sys.argv[2], 36, 68
KEEP = [0, 1, 2, 3, 6]                     # CV1 CV2 CV3 CV4 CV7
lines = open(f"{R}/results/0_final.string").read().splitlines()
N, n = 90, 7
cv = np.array([l.split() for l in lines[:N]], float)
rows = [l.split() for l in lines[N:] if l.strip()]
G = np.zeros((N, n, n))
for k in range(N):
    for i in range(n):
        v = np.array(rows[k*n+i], float); G[k, i, :i+1] = v; G[k, :i+1, i] = v
M = np.linalg.inv(G)                        # CV mass-metric tensor
G5 = np.linalg.inv(M[:, KEEP][:, :, KEEP])  # inverse metric of the 5-CV space
c5 = cv[:NLAST][:, KEEP]; g5 = G5[:NLAST]
d = np.diff(c5, axis=0); gm = 0.5*(g5[1:]+g5[:-1])
s = np.concatenate([[0], np.cumsum(np.sqrt(np.einsum('ki,kij,kj->k', d, gm, d)))])
snew = np.linspace(0, s[-1], NNEW)
new = np.column_stack([np.interp(snew, s, c5[:, j]) for j in range(5)])
gnew = np.array([[np.interp(x, s, g5[:, i, j]) for j in range(5) for i in range(5)] for x in snew]).reshape(NNEW, 5, 5)
# actual CVs of the final (sorted) structures, from extract_structures.py
chk = np.loadtxt(f"{R}/structures/node_cv_check.dat")
struct_node, struct_cv = chk[:, 0].astype(int), chk[:, 4:11][:, KEEP]
s_old = np.loadtxt(f"{R}/results/0_final_CV.string")[:, 0]
with open(f"{OUT}/guess", "w") as f:
    f.write(f"{NNEW}\n")
    for r in new: f.write(" ".join(f"{x:12.5e}" for x in r) + "\n")
pick = []
with open(f"{OUT}/node_structure_map.dat", "w") as f:
    f.write("# new_node  s5_new  old_node_structure  s7_old_node  dist5(amu^1/2 A)  CV1 CV2 CV3 CV4 CV7 (new node)\n")
    for i in range(NNEW):
        D = struct_cv - new[i]
        dist = np.sqrt(np.einsum('ki,ij,kj->k', D, gnew[i], D))
        k = int(np.argmin(dist)); pick.append(struct_node[k])
        f.write(f"{i+1:4d} {snew[i]:8.3f} {struct_node[k]:6d} {s_old[struct_node[k]-1]:8.3f} {dist[k]:8.3f}  "
                + " ".join(f"{x:7.3f}" for x in new[i]) + "\n")
print(f"5-CV path length {s[-1]:.3f} (7-CV s of node {NLAST}: {s_old[NLAST-1]:.3f}); spacing {s[-1]/(NNEW-1):.3f}")
print("picked:", pick); print("duplicates:", len(pick) - len(set(pick)))
