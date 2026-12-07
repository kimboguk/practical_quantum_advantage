"""Demo A3 -- Lindblad (dissipative) cooling: reach the ground state without
a good initial state.  Molecules: N2 (closed shell), NO (doublet), O2 (triplet).

Part 1 compares HF / CCSD / CCSD(T) against exact FCI; Part 2 (SQD) uses
quantum samples to choose a subspace. Both leave open the question in the
README: an ideal phase estimation returns the exact energy only with
probability |<psi0|psi_init>|^2, so it needs a good initial state.

Lindblad cooling removes that requirement. One ancilla qubit is coupled to the
molecule through an energy-filtered "jump" operator that can only LOWER the
energy, then reset; repeating this drains energy until the ground state is the
only state left (Ding, Chen, Lin, PRR 6, 033147 (2024); for ab initio
Hamiltonians: Li, Zhan, Lin, npj Quantum Inf. 11 (2025)).

What is simulated here (classically, exactly):
  * STO-3G, 1s cores frozen, 8 active orbitals (16 qubits under Jordan-Wigner):
      n2 : 10 electrons, singlet          (Ms = 0,   1,176 singlets)
      no : 11 electrons, doublet  (2Pi)   (Ms = 1/2, 1,008 doublets)
      o2 : 12 electrons, triplet  (3Sg-)  (Ms = 1,     378 triplets)
  * Start: the RHF/ROHF determinant (high-spin component, an exact spin
    eigenstate). Reference: frozen-core FCI (CASCI) in the same space.
  * Jump operators (all conserve electron number and total spin):
      one  : one-body excitations  E_pq + E_qp,  i(E_pq - E_qp)       (56 ops)
      pair : electron-pair hops    P_pq + P_qp,  i(P_pq - P_qp)       (56 ops)
             with P_pq = a+_{p,up} a+_{p,dn} a_{q,dn} a_{q,up}
    for all 28 orbital pairs, one per cooling step in a fixed cycle.
  * Energy filter f(w) = 1/2 [erf((w+a)/da) - erf((w+b)/db)],
    a = 2.5 x spectral width, da = a/5, b = db = gap above the (possibly
    degenerate) ground level (Li et al.).
  * One step = the exact ancilla channel of exp(-i sqrt(tau) (s+ x K + h.c.))
    followed by ancilla reset and exp(-i H tau); unravelled into 64 quantum
    trajectories (the ancilla outcome decides each jump).
  * Keep sqrt(tau)*||K|| below pi/2: beyond it the ancilla over-rotates and part
    of the population swings back (tau = 2 did this for NO; the script warns).

Honest limits:
  * K is built exactly from the eigen-decomposition of H. On a quantum
    computer it is a sequence of Hamiltonian-simulation blocks (time-domain
    filter); that compilation is not simulated here.
  * Frozen core: N2's FCI moves by at most 0.36 mEh from the all-electron
    numbers of run.py; errors are always against the frozen-core FCI.
  * 64 trajectories: one trajectory left in an excited state moves the mean by
    gap/64, so the time to chemical accuracy is noisy.
  * A classical simulation cannot show an advantage: this checks that the
    method converges and how long it takes, nothing more.

Run (as in LINDBLAD.md):
       python run_lindblad.py -m n2 --jumps one                 (one-body jumps only)
       python run_lindblad.py -m n2                             (one-body + pair, up to 1.5 A)
       python run_lindblad.py -m n2 --bonds 1.7,2.0,2.3,2.5,2.8,3.0 --T 12000 --tag long
       (same for -m no and -m o2)
Output: results/lindblad/lindblad_<mol>_<jumps>[_<tag>].csv and traces_*.npz
"""
from __future__ import annotations
import argparse
import os
import time
import numpy as np
from scipy.special import erf
from pyscf import gto, scf, mcscf, cc, fci, ao2mo
from pyscf.fci import spin_op, cistring

HERE = os.path.dirname(os.path.abspath(__file__))
NCAS = 8
CHEM_ACC_MEH = 1.6
PAIRS = [(p, q) for p in range(NCAS) for q in range(p + 1, NCAS)]
MOLECULES = {
    "n2": dict(atoms=("N", "N"), spin=0, nelecas=(5, 5)),
    "no": dict(atoms=("N", "O"), spin=1, nelecas=(6, 5)),
    "o2": dict(atoms=("O", "O"), spin=2, nelecas=(7, 5)),
}
_STRING_OPS = {}


def filt_hat(w, a, da, b, db):
    return 0.5 * (erf((w + a) / da) - erf((w + b) / db))


def string_ops(nel: int):
    """a+_p a_q on the strings of one spin with nel electrons."""
    if nel not in _STRING_OPS:
        link = cistring.gen_linkstr_index(range(NCAS), nel)
        n = link.shape[0]
        E = {(p, q): np.zeros((n, n)) for p in range(NCAS) for q in range(NCAS)}
        for s0 in range(n):
            for a, i, s1, sign in link[s0]:
                E[(a, i)][s1, s0] += sign
        _STRING_OPS[nel] = E
    return _STRING_OPS[nel]


def setup(name: str, R: float) -> dict:
    """Fixed-spin Hamiltonian (frozen 1s, 8 orbitals) and classical references."""
    spec = MOLECULES[name]
    ne, S = spec["nelecas"], spec["spin"] / 2
    a1, a2 = spec["atoms"]
    mol = gto.M(atom=f"{a1} 0 0 0; {a2} 0 0 {R}", basis="sto-3g", unit="Angstrom",
                spin=spec["spin"], verbose=0)
    mf = scf.RHF(mol) if spec["spin"] == 0 else scf.ROHF(mol)
    mf.conv_tol, mf.max_cycle = 1e-10, 300
    mf.kernel()
    mc = mcscf.CASCI(mf, NCAS, ne)
    mc.verbose = 0
    h1, ecore = mc.get_h1eff()
    h2 = ao2mo.restore(1, mc.get_h2eff(), NCAS)
    na, nb = cistring.num_strings(NCAS, ne[0]), cistring.num_strings(NCAS, ne[1])
    dim = na * nb
    h2e = fci.direct_spin1.absorb_h1e(h1, h2, NCAS, ne, 0.5)
    S2 = np.zeros((dim, dim))
    e = np.zeros(dim)
    for i in range(dim):
        e[:] = 0
        e[i] = 1
        S2[:, i] = spin_op.contract_ss(e.reshape(na, nb), NCAS, ne).ravel()
    ws, vs = np.linalg.eigh((S2 + S2.T) / 2)
    B = vs[:, np.abs(ws - S * (S + 1)) < 1e-6]      # orthonormal basis of spin S
    del S2
    HB = np.empty_like(B)
    for j in range(B.shape[1]):
        HB[:, j] = fci.direct_spin1.contract_2e(h2e, B[:, j].reshape(na, nb), NCAS, ne).ravel()
    Hs = B.T @ HB
    E, V = np.linalg.eigh((Hs + Hs.T) / 2)
    E = E + ecore
    hf = np.zeros(dim)
    hf[0] = 1.0                                       # aufbau (RHF/ROHF) determinant
    c_hf = V.T @ (B.T @ hf)
    mycc = cc.CCSD(mf, frozen=2)
    mycc.verbose, mycc.conv_tol, mycc.max_cycle = 0, 1e-9, 300
    try:
        mycc.kernel()
    except np.linalg.LinAlgError:                     # DIIS can become singular far from equilibrium
        mycc.diis = False
        mycc.kernel()
    et = mycc.ccsd_t()
    ground = np.abs(E - E[0]) < 1e-6                  # NO's 2Pi ground level is twofold degenerate
    return dict(R=R, B=B, E=E, V=V, c_hf=c_hf, na=na, nb=nb, ne=ne, ground=ground,
                E_HF=mf.e_tot, E_CCSD=mycc.e_tot, E_CCSDT=mycc.e_tot + et,
                ccsd_conv=bool(mycc.converged), E_FCI=E[0],
                hf_overlap2=float(np.sum(c_hf[ground] ** 2)), gap=float(E[~ground][0] - E[0]),
                ndeg=int(ground.sum()))


def operators_in_eigenbasis(d: dict, kind: str):
    """Jump operators A (before filtering) as matrices in the fixed-spin eigenbasis."""
    BV = d["B"] @ d["V"]
    Ea, Eb = string_ops(d["ne"][0]), string_ops(d["ne"][1])
    C = np.ascontiguousarray(BV.T.reshape(-1, d["na"], d["nb"]))
    mats = []
    for (p, q) in PAIRS:
        for sign in (+1, -1):                         # A+A^dag  and  (A-A^dag) [times i: a phase only]
            if kind == "one":
                Ma = Ea[(p, q)] + sign * Ea[(q, p)]
                Mb = Eb[(p, q)] + sign * Eb[(q, p)]
                AC = np.matmul(Ma, C) + np.matmul(C, Mb.T)
            else:                                     # pair hop = E^up_pq E^dn_pq
                AC = (np.matmul(np.matmul(Ea[(p, q)], C), Eb[(p, q)].T)
                      + sign * np.matmul(np.matmul(Ea[(q, p)], C), Eb[(q, p)].T))
            mats.append(BV.T @ AC.reshape(C.shape[0], -1).T)
    return mats


def build_ops(d: dict, tau: float, kinds):
    """Kraus pair (no-jump M0, jump M1) of one ancilla step, per filtered jump operator."""
    E = d["E"]
    a = 2.5 * (E[-1] - E[0])
    F = filt_hat(E[:, None] - E[None, :], a, a / 5, d["gap"], d["gap"])   # (i, j): j -> i
    M0s, M1s, kmax = [], [], 0.0
    for kind in kinds:
        for A in operators_in_eigenbasis(d, kind):
            K = F * A
            lam, U = np.linalg.eigh(K.T @ K)
            s = np.sqrt(np.clip(lam, 0, None))
            kmax = max(kmax, s.max())
            th = np.sqrt(tau) * s
            M0s.append((U * np.cos(th)) @ U.T)
            sinc = np.where(s > 1e-12, np.sin(th) / np.where(s > 1e-12, s, 1.0), np.sqrt(tau))
            M1s.append(K @ ((U * sinc) @ U.T))
    if np.sqrt(tau) * kmax > np.pi / 2:
        print(f"  warning: sqrt(tau)*||K|| = {np.sqrt(tau) * kmax:.2f} > pi/2, the ancilla over-rotates")
    return M0s, M1s


def run_traj(d, M0s, M1s, tau, T, ntraj=64, seed=0):
    rng = np.random.default_rng(seed)
    E, g = d["E"], d["ground"]
    nsteps = int(round(T / tau))
    psi = np.tile(d["c_hf"][:, None], (1, ntraj)).astype(complex)
    phase = np.exp(-1j * E * tau)[:, None]
    every = max(1, nsteps // 600)
    rec = []
    for k in range(nsteps + 1):
        if k % every == 0:
            pr = np.abs(psi) ** 2
            en = pr.T @ E
            rec.append((k * tau, en.mean(), en.std() / np.sqrt(ntraj), pr[g].sum(0).mean()))
        if k == nsteps:
            break
        j = k % len(M0s)
        a1 = M1s[j] @ psi.real + 1j * (M1s[j] @ psi.imag)
        jump = rng.random(ntraj) < np.sum(np.abs(a1) ** 2, axis=0)
        a0 = M0s[j] @ psi.real + 1j * (M0s[j] @ psi.imag)
        new = np.where(jump[None, :], a1, a0)
        psi = phase * (new / np.linalg.norm(new, axis=0, keepdims=True))
    return np.array(rec)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("-m", "--molecule", default="n2", choices=sorted(MOLECULES))
    ap.add_argument("--bonds", default="0.9,1.0,1.1,1.2,1.3,1.5")
    ap.add_argument("--jumps", default="one+pair", choices=["one", "one+pair"])
    ap.add_argument("--tau", type=float, default=0.5)
    ap.add_argument("--T", type=float, default=3000.0)
    ap.add_argument("--ntraj", type=int, default=64)
    ap.add_argument("--tag", default="", help="suffix for the output file names")
    args = ap.parse_args()
    kinds = ("one",) if args.jumps == "one" else ("one", "pair")
    tag = f"{args.molecule}_" + args.jumps.replace("+", "_") + (f"_{args.tag}" if args.tag else "")
    out = os.path.join(HERE, "results", "lindblad")
    os.makedirs(out, exist_ok=True)
    rows, traces = [], {}
    for R in [float(x) for x in args.bonds.split(",")]:
        t0 = time.time()
        d = setup(args.molecule, R)
        M0s, M1s = build_ops(d, args.tau, kinds)
        rec = run_traj(d, M0s, M1s, args.tau, args.T, args.ntraj)
        err = 1000 * (rec[:, 1] - d["E_FCI"])
        bad = np.where(err >= CHEM_ACC_MEH)[0]
        t_chem = rec[0, 0] if len(bad) == 0 else (rec[bad[-1] + 1, 0] if bad[-1] + 1 < len(rec) else np.nan)
        traces[str(R)] = rec
        rows.append(dict(R=R, E_HF=d["E_HF"], E_CCSD=d["E_CCSD"], E_CCSDT=d["E_CCSDT"],
                         ccsd_converged=d["ccsd_conv"], E_FCI_FC=d["E_FCI"], E_lindblad=rec[-1, 1],
                         err_lindblad_meh=err[-1], err_ccsdt_meh=1000 * (d["E_CCSDT"] - d["E_FCI"]),
                         hf_overlap2=d["hf_overlap2"], gap=d["gap"], ground_degeneracy=d["ndeg"],
                         t_chem_acc=t_chem, ground_pop_final=rec[-1, 3]))
        print(f"{args.molecule} R={R}: Lindblad err {err[-1]:.3f} mEh, CCSD(T) err "
              f"{rows[-1]['err_ccsdt_meh']:.1f} mEh, |<HF|0>|^2={d['hf_overlap2']:.3f}, "
              f"t(chem.acc.)={t_chem}, {time.time() - t0:.0f}s", flush=True)
        keys = list(rows[0])
        with open(os.path.join(out, f"lindblad_{tag}.csv"), "w") as fh:
            fh.write(",".join(keys) + "\n")
            for r in rows:
                fh.write(",".join(str(r[k]) for k in keys) + "\n")
        np.savez(os.path.join(out, f"traces_{tag}.npz"), **traces)


if __name__ == "__main__":
    main()
