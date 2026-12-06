"""Demo A3 -- Lindblad (dissipative) cooling: reach the ground state without
a good initial state.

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
  * N2 / STO-3G, 1s cores frozen: 10 electrons in 8 active orbitals
    (16 qubits under Jordan-Wigner; 3,136 determinants with Ms = 0).
  * Jump operators (all conserve electron number and total spin, so the
    dynamics stays in the 1,176 singlets):
      one  : one-body excitations  E_pq + E_qp,  i(E_pq - E_qp)       (56 ops)
      pair : electron-pair hops    P_pq + P_qp,  i(P_pq - P_qp)       (56 ops)
             with P_pq = a+_{p,up} a+_{p,dn} a_{q,dn} a_{q,up}
    for all 28 orbital pairs, used one per cooling step in a fixed cycle.
    `--jumps one` reproduces the one-body-only set of Li et al.
  * Energy filter f(w) = 1/2 [erf((w+a)/da) - erf((w+b)/db)],
    a = 2.5 x spectral width, da = a/5, b = db = singlet gap (Li et al.).
  * One step = the exact ancilla channel of exp(-i sqrt(tau) (s+ x K + h.c.))
    followed by ancilla reset and exp(-i H tau); unravelled into quantum
    trajectories (the ancilla outcome decides each jump).
  * Start: the Hartree-Fock determinant. Reference: frozen-core FCI (CASCI).

Honest limits:
  * The filtered jump K is built exactly from the eigen-decomposition of H.
    On a quantum computer it is a sequence of Hamiltonian-simulation blocks
    (time-domain filter); that compilation is not simulated here.
  * Frozen core: FCI moves by at most 0.36 mEh from the all-electron numbers
    of run.py; errors are always against the frozen-core FCI.
  * 64 trajectories: one trajectory left in an excited state moves the mean
    by gap/64 (about 3-7 mEh here), so the time to chemical accuracy is noisy.
  * A classical simulation cannot show an advantage: this checks that the
    method converges and how long it takes, nothing more.

Run (as in LINDBLAD.md, ~2 min per bond length on 2 cores):
       python run_lindblad.py --jumps one                       (one-body jumps only)
       python run_lindblad.py                                   (one-body + pair jumps)
       python run_lindblad.py --bonds 1.7,2.0,2.3,2.5,2.8,3.0,4.0 --tau 2 --T 12000 --tag long
                                                                (longer cooling, stretched bonds)
Output: results/lindblad/lindblad_n2_<jumps>.csv, results/lindblad/traces_<jumps>.npz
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
NCAS, NELE = 8, (5, 5)
CHEM_ACC_MEH = 1.6
PAIRS = [(p, q) for p in range(NCAS) for q in range(p + 1, NCAS)]


def filt_hat(w, a, da, b, db):
    return 0.5 * (erf((w + a) / da) - erf((w + b) / db))


def one_spin_excitations():
    """E^sigma_pq = a+_p a_q on the strings of one spin (same for up and down)."""
    link = cistring.gen_linkstr_index(range(NCAS), NELE[0])
    n = link.shape[0]
    E = {(p, q): np.zeros((n, n)) for p in range(NCAS) for q in range(NCAS)}
    for s0 in range(n):
        for a, i, s1, sign in link[s0]:
            E[(a, i)][s1, s0] += sign
    return E


ESPIN = one_spin_excitations()


def n2_setup(R: float) -> dict:
    """Singlet-sector Hamiltonian of N2/STO-3G (frozen 1s) and classical references."""
    mol = gto.M(atom=f"N 0 0 0; N 0 0 {R}", basis="sto-3g", unit="Angstrom", verbose=0)
    mf = scf.RHF(mol).run(conv_tol=1e-10)
    mc = mcscf.CASCI(mf, NCAS, NELE)
    mc.verbose = 0
    h1, ecore = mc.get_h1eff()
    h2 = ao2mo.restore(1, mc.get_h2eff(), NCAS)
    na = cistring.num_strings(NCAS, NELE[0])
    dim = na * na
    h2e = fci.direct_spin1.absorb_h1e(h1, h2, NCAS, NELE, 0.5)
    S2 = np.zeros((dim, dim))
    e = np.zeros(dim)
    for i in range(dim):
        e[:] = 0
        e[i] = 1
        S2[:, i] = spin_op.contract_ss(e.reshape(na, na), NCAS, NELE).ravel()
    ws, vs = np.linalg.eigh((S2 + S2.T) / 2)
    B = vs[:, np.abs(ws) < 1e-6]                 # orthonormal singlet basis
    del S2
    HB = np.empty_like(B)
    for j in range(B.shape[1]):
        HB[:, j] = fci.direct_spin1.contract_2e(h2e, B[:, j].reshape(na, na), NCAS, NELE).ravel()
    Hs = B.T @ HB
    E, V = np.linalg.eigh((Hs + Hs.T) / 2)
    E = E + ecore
    hf = np.zeros(dim)
    hf[0] = 1.0                                  # aufbau determinant
    c_hf = V.T @ (B.T @ hf)
    mycc = cc.CCSD(mf, frozen=2)
    mycc.verbose = 0
    mycc.conv_tol = 1e-9
    mycc.max_cycle = 300
    try:
        mycc.kernel()
    except np.linalg.LinAlgError:        # DIIS can become singular far from equilibrium
        mycc.diis = False
        mycc.kernel()
    et = mycc.ccsd_t()
    return dict(R=R, B=B, E=E, V=V, c_hf=c_hf, na=na,
                E_HF=mf.e_tot, E_CCSD=mycc.e_tot, E_CCSDT=mycc.e_tot + et,
                ccsd_conv=bool(mycc.converged), E_FCI=E[0])


def operators_in_eigenbasis(d: dict, kind: str):
    """Jump operators A (before filtering) as matrices in the singlet eigenbasis."""
    BV = d["B"] @ d["V"]
    na = d["na"]
    C = np.ascontiguousarray(BV.T.reshape(-1, na, na))     # eigenvectors as (alpha, beta) arrays
    mats = []
    for (p, q) in PAIRS:
        for sign in (+1, -1):                    # A+A^dag  and  (A-A^dag) [times i: a phase only]
            if kind == "one":
                M = ESPIN[(p, q)] + sign * ESPIN[(q, p)]
                AC = np.matmul(M, C) + np.matmul(C, M.T)
            else:                                # pair hop = E^up_pq E^dn_pq
                A1, A2 = ESPIN[(p, q)], ESPIN[(q, p)]
                AC = np.matmul(np.matmul(A1, C), A1.T) + sign * np.matmul(np.matmul(A2, C), A2.T)
            mats.append(BV.T @ AC.reshape(C.shape[0], -1).T)
    return mats


def build_ops(d: dict, tau: float, kinds):
    """Kraus pair (no-jump M0, jump M1) of one ancilla step, per filtered jump operator."""
    E = d["E"]
    gap, width = E[1] - E[0], E[-1] - E[0]
    a = 2.5 * width
    F = filt_hat(E[:, None] - E[None, :], a, a / 5, gap, gap)   # (i, j): transition j -> i
    M0s, M1s = [], []
    for kind in kinds:
        for A in operators_in_eigenbasis(d, kind):
            K = F * A
            lam, U = np.linalg.eigh(K.T @ K)
            s = np.sqrt(np.clip(lam, 0, None))
            th = np.sqrt(tau) * s
            M0s.append((U * np.cos(th)) @ U.T)
            sinc = np.where(s > 1e-12, np.sin(th) / np.where(s > 1e-12, s, 1.0), np.sqrt(tau))
            M1s.append(K @ ((U * sinc) @ U.T))
    return M0s, M1s


def run_traj(d, M0s, M1s, tau, T, ntraj=64, seed=0):
    rng = np.random.default_rng(seed)
    E = d["E"]
    nsteps = int(round(T / tau))
    psi = np.tile(d["c_hf"][:, None], (1, ntraj)).astype(complex)
    phase = np.exp(-1j * E * tau)[:, None]
    every = max(1, nsteps // 600)
    rec = []
    for k in range(nsteps + 1):
        if k % every == 0:
            pr = np.abs(psi) ** 2
            en = pr.T @ E
            rec.append((k * tau, en.mean(), en.std() / np.sqrt(ntraj), pr[0].mean()))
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
    ap.add_argument("--bonds", default="0.9,1.0,1.1,1.2,1.3,1.5,1.7,2.0,2.3,2.5,2.8,3.0,4.0")
    ap.add_argument("--jumps", default="one+pair", choices=["one", "one+pair"])
    ap.add_argument("--tau", type=float, default=0.5)
    ap.add_argument("--T", type=float, default=3000.0)
    ap.add_argument("--ntraj", type=int, default=64)
    ap.add_argument("--tag", default="", help="suffix for the output file names")
    args = ap.parse_args()
    kinds = ("one",) if args.jumps == "one" else ("one", "pair")
    tag = args.jumps.replace("+", "_") + (f"_{args.tag}" if args.tag else "")
    out = os.path.join(HERE, "results", "lindblad")
    os.makedirs(out, exist_ok=True)
    rows, traces = [], {}
    for R in [float(x) for x in args.bonds.split(",")]:
        t0 = time.time()
        d = n2_setup(R)
        M0s, M1s = build_ops(d, args.tau, kinds)
        rec = run_traj(d, M0s, M1s, args.tau, args.T, args.ntraj)
        err = 1000 * (rec[:, 1] - d["E_FCI"])
        bad = np.where(err >= CHEM_ACC_MEH)[0]
        t_chem = rec[0, 0] if len(bad) == 0 else (rec[bad[-1] + 1, 0] if bad[-1] + 1 < len(rec) else np.nan)
        traces[str(R)] = rec
        rows.append(dict(R=R, E_HF=d["E_HF"], E_CCSD=d["E_CCSD"], E_CCSDT=d["E_CCSDT"],
                         ccsd_converged=d["ccsd_conv"], E_FCI_FC=d["E_FCI"], E_lindblad=rec[-1, 1],
                         err_lindblad_meh=err[-1], err_ccsdt_meh=1000 * (d["E_CCSDT"] - d["E_FCI"]),
                         hf_overlap2=d["c_hf"][0] ** 2, singlet_gap=d["E"][1] - d["E"][0],
                         t_chem_acc=t_chem, ground_pop_final=rec[-1, 3]))
        print(f"R={R}: Lindblad err {err[-1]:.3f} mEh, CCSD(T) err {rows[-1]['err_ccsdt_meh']:.1f} mEh, "
              f"|<HF|0>|^2={rows[-1]['hf_overlap2']:.3f}, t(chem.acc.)={t_chem}, {time.time() - t0:.0f}s",
              flush=True)
        keys = list(rows[0])
        with open(os.path.join(out, f"lindblad_n2_{tag}.csv"), "w") as fh:
            fh.write(",".join(keys) + "\n")
            for r in rows:
                fh.write(",".join(str(r[k]) for k in keys) + "\n")
        np.savez(os.path.join(out, f"traces_{tag}.npz"), **traces)


if __name__ == "__main__":
    main()
