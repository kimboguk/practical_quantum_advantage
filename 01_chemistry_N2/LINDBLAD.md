# Part 3 — Lindblad cooling: reaching the ground state without a good initial state

**One-line claim:** dissipative (Lindblad) cooling removes the condition that
limits phase estimation in Part 1 — it starts from Hartree–Fock even where HF
overlaps the true ground state by only 7 %, and near equilibrium it reaches the
exact FCI energy far inside chemical accuracy. **But** in the strongly
correlated region the cooling becomes very slow, and on this small molecule
plain phase estimation from HF is still cheaper.

## Why try it

Part 1 ends with a condition: an ideal quantum computer running phase
estimation (QPE) returns the exact energy only with probability
|⟨ψ₀|ψ_init⟩|², so it needs a good initial state. Part 2 (SQD) samples a
subspace but stays 4–24 mEh from FCI. Lindblad cooling attacks the initial-state
problem directly: an ancilla qubit takes energy out of the molecule and is reset,
over and over, until only the ground state is left. It needs no variational
parameters and in principle no overlap at all.

## How it works (one cooling step)

1. Put one ancilla qubit in |0⟩.
2. Couple it to the molecule through a **filtered jump operator**
   K = ∫ f(s) e^{iHs} A e^{−iHs} ds. The filter keeps only the parts of A that
   *lower* the energy (f̂(ω) ≈ 1 for ω < 0, ≈ 0 for ω > 0), so K|ground⟩ = 0.
3. Reset the ancilla, then let the molecule evolve under H.

Averaged over steps, the molecule follows a Lindblad master equation whose only
steady state is the ground state (Ding, Chen, Lin, *PRR* 6, 033147 (2024);
ab initio version: Li, Zhan, Lin, *npj Quantum Inf.* 11 (2025)).

## What is simulated

| item | choice |
|---|---|
| molecule | N₂ / STO-3G, same bond lengths as Part 1 |
| active space | 1s cores frozen: 10 electrons in 8 orbitals (16 qubits, 3,136 determinants, 1,176 singlets) |
| jump operators A | **one-body**: E_pq + E_qp and i(E_pq − E_qp), all 28 orbital pairs (56 ops); **pair**: the same with electron-pair hops P_pq = a†_{p↑}a†_{p↓}a_{q↓}a_{q↑} (56 more). All conserve electron number and spin. One operator per step, in a fixed cycle. |
| filter | f̂(ω) = ½[erf((ω+a)/δa) − erf((ω+b)/δb)], a = 2.5 × spectral width, δa = a/5, b = δb = singlet gap (Li et al.) |
| simulation | exact ancilla channel per step, unravelled into 64 quantum trajectories; step τ = 0.5, total time 3,000 a.u.; for 1.7 Å and beyond also τ = 2, 12,000 a.u. |
| start / reference | Hartree–Fock determinant / frozen-core FCI (CASCI) |

Freezing the cores moves FCI by at most 0.36 mEh relative to the all-electron
numbers of Part 1 (0.36 mEh at 0.9 Å, under 0.2 mEh beyond 1.5 Å), so errors in
mEh can be compared across the parts.

## Result

![N2 Lindblad cooling](figures/lindblad/n2_lindblad.png)

**a** |error| against FCI along the bond. **b** error versus cooling time at
2.0 Å (solid) and 3.0 Å (dashed). **c** squared overlap of HF with the exact
ground state — the success probability of one QPE run started from HF.

Error vs FCI in mEh (CCSD(T) and Lindblad: frozen core; SQD: Part 2, IonQ noisy
simulator, all-electron):

| R (Å) | \|⟨HF\|0⟩\|² | CCSD(T) | SQD | Lindblad one-body (3,000 a.u.) | Lindblad one-body + pair | time to chem. acc. (a.u.) |
|---:|---:|---:|---:|---:|---:|---:|
| 0.9 | 0.954 | +0.7 | | 0.004 | 0.007 | 125 |
| 1.0 | 0.938 | +1.2 | | 0.002 | 0.012 | 190 |
| 1.1 | 0.917 | +2.2 | +12.6 | 0.003 | 0.005 | 195 |
| 1.2 | 0.889 | +3.8 | | 0.004 | 0.028 | 580 |
| 1.3 | 0.852 | +6.1 | | 0.003 | 0.017 | 640 |
| 1.5 | 0.737 | +10.8 | +9.9 | 0.043 | 0.057 | 1,255 |
| 1.7 | 0.540 | +0.8 | | 5.9 | 0.11* | 9,460* |
| 2.0 | 0.246 | −108.5 | +9.5 | 58.5 | 0.55* | 11,000* |
| 2.3 | 0.129 | +362 (unconv.) | | 120.1 | 12.6* | not reached |
| 2.5 | 0.099 | +321 (unconv.) | +3.6 | 160.3 | 28.0* | not reached |
| 2.8 | 0.078 | +365 (unconv.) | | 210.5 | 45.6* | not reached |
| 3.0 | 0.072 | +299 (unconv.) | | 225.5 | 32.1* | not reached |

\* longer run (τ = 2, 12,000 a.u.); other one-body + pair entries are τ = 0.5,
3,000 a.u. "Time to chem. acc." is when the trajectory-averaged error last
crosses 1.6 mEh; with 64 trajectories one straggler in an excited state adds
gap/64 (3–7 mEh), so these times are noisy. CCSD(T) at unconverged points
changes from run to run (Part 1 reports +346 at 2.3 Å).

Dissociation energy to 3.0 Å, D_e = E(3.0 Å) − E_min, in mEh: FCI **238.6**;
Lindblad one-body + pair 270.7 (off by +32, because 3.0 Å is not yet cooled);
Lindblad one-body 464.1; CCSD(T) 533.7 (CCSD unconverged at 3.0 Å); HF 1016.7.

### How to read it

- **Near equilibrium it works very well.** Up to 1.5 Å, cooling from HF ends
  0.002–0.06 mEh from FCI within 125–1,300 a.u. — two to three orders of
  magnitude closer than CCSD(T) (which leaves chemical accuracy already at
  1.1 Å) or SQD, and without any variational optimization.
- **Stretched bonds trap the cooling.** At 3.0 Å seven singlet states sit
  0.2457–0.2468 Ha above the ground state. One-body jumps move population among
  them but almost never down to the ground state: their filtered rate to the
  ground state is 0–0.0035, while their total rate out of these states is ≈ 0.096.
  Transitions *between* the near-degenerate states have ω ≈ 0, which the filter
  suppresses. The cooling stalls at ≈ 0.22 Ha.
- **Pair jumps open the exit.** Electron-pair hops connect the trapped states
  to the ground state directly (rates 0.03–0.10 at 3.0 Å). At 2.0 Å and
  3,000 a.u. the error drops from 58.5 to 11.9 mEh; given 12,000 a.u. it reaches
  0.55 mEh. Beyond 2.0 Å it still does not reach chemical accuracy in 12,000
  a.u.; the slow tail decays with a time constant of roughly 7,000–12,000 a.u.
  (exponential fit to the second half), which extrapolates to 24,000–54,000 a.u.
- **The choice of jump operators is the physics, not a detail.** The same
  algorithm with one-body jumps fails exactly where strong correlation sets
  in; the operators have to be able to move electron *pairs*, as the bond
  breaking does.

## Is it better than phase estimation here? Not on this molecule

What matters on hardware is the total Hamiltonian-simulation time. As an
order-of-magnitude estimate (constant factors and circuit compilation ignored):

- **QPE from HF:** about π/ε of evolution per run for precision ε = 1.6 mEh,
  repeated 1/|⟨HF|0⟩|² times.
- **Lindblad:** each step's filter integrates over s ∈ [−S, S] with S = 10/gap,
  so a step costs ≈ 2S of evolution, times the number of steps T/τ.

| R | QPE from HF | Lindblad, 12,000 a.u. (τ = 2) | 1,000 a.u. of Lindblad, then QPE |
|---:|---:|---:|---:|
| 2.0 Å | 8.0 × 10³ | 6.1 × 10⁵ | 5.4 × 10⁴ |
| 3.0 Å | 2.7 × 10⁴ | 4.9 × 10⁵ | 4.6 × 10⁴ |

(atomic units of Hamiltonian evolution; after 1,000 a.u. of cooling the
ground-state population is 0.73 at 2.0 Å and 0.38 at 3.0 Å.)

On N₂/STO-3G the HF overlap only falls to 0.072, so QPE needs about 14 tries
at 3.0 Å — cheap. Lindblad pays ≈ 2S ≈ 80–100 a.u. of evolution per step and
needs thousands of steps in the strongly correlated region. Lindblad cooling
only pays off when the overlap becomes so small that 1/|⟨HF|0⟩|² explodes —
expected for large active spaces, which no classical simulation can show.

## Where Lindblad can still improve

1. **Jump operators.** Pair hops already turned a stalled curve into one that
   converges to 2.0 Å. General double excitations, or operators taken from the
   Hamiltonian's own two-body terms, are the next candidates.
2. **Filter design.** The filter window S = 10/gap dominates the cost per step,
   and b = gap is what blocks the ω ≈ 0 moves inside the trapped manifold.
   Optimized filters with shorter windows (e.g. Elman, arXiv:2609.31266) attack
   both.
3. **Hybrid use.** Use a short Lindblad stage to raise the overlap, then QPE —
   or start Lindblad from SQD's subspace state instead of HF. On this molecule
   the hybrid does not beat plain QPE (table above), but it does when the HF
   overlap is tiny.
4. **Early fault tolerance.** Lindblad needs one ancilla and keeps re-cooling
   states that errors excite; QPE needs long coherent circuits. That robustness
   is a separate argument, not tested here.

## What this does NOT prove (honest limits)

- **Classical simulation.** The filtered jump K is built exactly from the
  eigendecomposition of H; on a quantum computer it is a sequence of
  Hamiltonian-simulation blocks, whose compilation and errors are not simulated.
- **Frozen core and STO-3G.** A method comparison in one small basis, as in
  Part 1; absolute energies are far from experiment.
- **Cost model.** The QPE/Lindblad comparison is an order-of-magnitude estimate
  of evolution time, not a gate count.
- **No advantage claim.** Everything here runs on a laptop; the regime where
  Lindblad cooling would beat QPE (exponentially small overlap) is exactly the
  one a classical simulation cannot reach.

## Run

```bash
python run_lindblad.py --jumps one                     # one-body jumps   -> results/lindblad/lindblad_n2_one.csv
python run_lindblad.py                                 # one-body + pair  -> results/lindblad/lindblad_n2_one_pair.csv
python run_lindblad.py --bonds 1.7,2.0,2.3,2.5,2.8,3.0 --tau 2 --T 12000 --tag long
                                                       # longer cooling   -> results/lindblad/lindblad_n2_one_pair_long.csv
python plot_lindblad.py                                # -> figures/lindblad/n2_lindblad.png
```

About two minutes per bond length on two CPU cores (PySCF + NumPy only; no
quantum SDK needed).
