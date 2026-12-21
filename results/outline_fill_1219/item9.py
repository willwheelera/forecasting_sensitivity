"""Item 9: share of draws for which holding (rule C, 2 MWh/1 MW, hours 16-19, first bus) pays more than a payment K, per MWh stored = rev_0/2.
theta0 row = theta 0. Equal-weight draws (tracker-law draws, not stratified); se by bootstrap of draws (1000, seed [seed,1219,9]).
flip = share of draws whose better choice differs from the choice at theta0; 'sure' flip counts only draws where |V_j - K| > 2 se_j."""
import numpy as np, pandas as pd
D = {"ny": ("ny_is_prod_scarcity_iso", 20261900, [50.0]), "texas2k": ("texas2k_is_prod_scarcity_iso_fs6000", 20261950, [])}
rows = []
for case, (d, seed, extraK) in D.items():
    r = pd.read_parquet(f"results/joint_hours/{d}/draws.parquet")
    t0, r = r[r.theta == 0].iloc[0], r[r.theta > 0]
    V, se = r.rev_0.to_numpy() / 2, r.se_rev_0.to_numpy() / 2
    V0, M0 = t0.rev_0 / 2, t0.mean_0
    rng = np.random.default_rng([seed, 1219, 9]); idx = rng.integers(0, len(V), (1000, len(V)))
    print(case, "V0 (rev/2, $/MWh) %.2f se %.2f; theta0 mean evening price %.2f; draws V mean %.2f sd %.2f; median se_j %.2f" % (V0, t0.se_rev_0 / 2, M0, V.mean(), V.std(), np.median(se)))
    for lab, K in [("0.8 V0", .8 * V0), ("0.9 V0", .9 * V0), ("V0", V0), ("1.1 V0", 1.1 * V0), ("1.2 V0", 1.2 * V0), ("theta0 mean price", M0)] + [(f"K={k}", k) for k in extraK]:
        hold0 = V0 > K
        hold = V > K
        sure_hold = V - K > 2 * se; sure_acc = K - V > 2 * se
        raw = hold.mean(); flip = (hold != hold0).mean()
        sureflip = (sure_acc if hold0 else sure_hold).mean()
        bs = lambda x: x[idx].mean(1).std()
        rows.append((case, lab, K, "hold" if hold0 else "accept", raw, bs(hold), flip, bs(hold != hold0), sureflip, bs(sure_acc if hold0 else sure_hold)))
df = pd.DataFrame(rows, columns="case K_label K choice_at_theta0 share_hold se_hold flip se_flip flip_2se se_flip_2se".split())
pd.set_option("display.width", 220); print(df.round(4).to_string()); df.to_parquet("results/outline_fill_1219/item9.parquet")
