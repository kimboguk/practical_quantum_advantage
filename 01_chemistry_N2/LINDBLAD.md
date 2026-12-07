# Part 3 — Lindblad cooling: reaching the ground state without a good initial state

**One-line claim:** dissipative (Lindblad) cooling removes the condition that
limits phase estimation in Part 1. Started from Hartree–Fock, it reaches the
exact (FCI) energy far inside chemical accuracy for N₂ up to 2.3 Å and for O₂
up to 2.5 Å. It also reaches O₂ at 2.8–3.0 Å, where the Hartree–Fock start
has **zero** overlap with the ground state and phase estimation from it cannot
work at all. **But** cooling is slow once the bond is strongly correlated
(N₂ beyond 2.3 Å, NO beyond 1.7 Å). Wherever Hartree–Fock still overlaps the
ground state, plain phase estimation is cheaper on these small molecules.

## Why try it

Part 1 ends with a condition: an ideal quantum computer running phase
estimation (QPE) returns the exact energy only with probability
|⟨ψ₀|ψ_init⟩|², so it needs a good initial state. Part 2 (SQD) samples a
subspace but stays 4–13 mEh from FCI. Lindblad cooling attacks the
initial-state problem directly: an ancilla qubit takes energy out of the
molecule and is reset, over and over, until only the ground state is left. It
needs no variational parameters and in principle no overlap at all.

Open-shell molecules are included because they are the harder case for
classical methods: NO has one unpaired electron (doublet, ²Π) and O₂ two
(triplet, ³Σg⁻).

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
| molecules | N₂ (singlet), NO (doublet, ²Π), O₂ (triplet, ³Σg⁻); STO-3G; bond lengths 0.9–3.0 Å as in Part 1 |
| active space | 1s cores frozen, 8 active orbitals (16 qubits): N₂ 10 e⁻ (1,176 singlets), NO 11 e⁻ (1,008 doublets), O₂ 12 e⁻ (378 triplets) |
| jump operators A | **one-body**: E_pq + E_qp and i(E_pq − E_qp), all 28 orbital pairs (56 ops); **pair**: the same with electron-pair hops P_pq = a†_{p↑}a†_{p↓}a_{q↓}a_{q↑} (56 more). All conserve electron number and total spin. One operator per step, in a fixed cycle. |
| filter | f̂(ω) = ½[erf((ω+a)/δa) − erf((ω+b)/δb)], a = 2.5 × spectral width, δa = a/5, b = δb = gap above the (possibly degenerate) ground level (Li et al.) |
| simulation | exact ancilla channel per step, unravelled into 64 quantum trajectories; step τ = 0.5. Up to 1.5 Å: 3,000 a.u. of cooling. From 1.7 Å on (one-body + pair): 12,000 a.u. |
| start / reference | RHF (N₂) or high-spin ROHF (NO, O₂) determinant / frozen-core FCI (CASCI) in the same spin sector |

Freezing the cores moves N₂'s FCI by at most 0.36 mEh relative to the
all-electron numbers of Part 1 (0.36 mEh at 0.9 Å, under 0.2 mEh beyond
1.5 Å), so errors in mEh can be compared across the parts. NO's ground level
is twofold degenerate (²Π) at every bond length, and O₂'s becomes twofold
degenerate from 2.8 Å; "ground-state population" and the HF overlap are summed
over the degenerate level.

### Step size: keep √τ·‖K‖ below π/2

One cooling step rotates the ancilla by an angle √τ·‖K‖. Past π/2 it
over-rotates and part of the population swings back up. An earlier run with
τ = 2 broke this rule for NO (√2 × 2.0 ≈ 2.8 > π/2): at 1.7 Å it ended 10.5 mEh
from FCI, against 0.36 mEh for τ = 0.5 with a quarter of the time. All results
below use τ = 0.5, and `run_lindblad.py` warns when the rule is broken.
Checked at 1.7–3.0 Å for all three molecules, the largest one-body ‖K‖ is
1.8–2.1 and the largest pair ‖K‖ 1.0–1.1, so √τ·‖K‖ is at most 1.50 at τ = 0.5
and 2.6–3.0 at τ = 2. The τ = 2 runs also left N₂ further from FCI at
every bond length from 1.7 to 3.0 Å (e.g. 12.6 against 0.46 mEh at 2.3 Å). For stretched O₂ they happened
to end lower (0.3 and 0.1 mEh at 2.8 and 3.0 Å), but they break the rule and
are not used.

## Result: N₂

![N2 Lindblad cooling](figures/lindblad/n2_lindblad.png)

**a** |error| against FCI along the bond. **b** error versus cooling time at
2.0 Å (solid) and 3.0 Å (dashed). **c** squared overlap of HF with the exact
ground state — the success probability of one QPE run started from HF.

Error vs FCI in mEh (CCSD(T) and Lindblad: frozen core; SQD: Part 2, IonQ noisy
simulator, all-electron):

| R (Å) | \|⟨HF\|0⟩\|² | CCSD(T) | SQD | Lindblad one-body (3,000 a.u.) | Lindblad one-body + pair | ground-state pop. at end |
|---:|---:|---:|---:|---:|---:|---:|
| 0.9 | 0.954 | +0.7 | | 0.004 | 0.007 | 1.000 |
| 1.0 | 0.938 | +1.2 | | 0.002 | 0.012 | 1.000 |
| 1.1 | 0.917 | +2.2 | +12.6 | 0.003 | 0.005 | 1.000 |
| 1.2 | 0.889 | +3.8 | | 0.004 | 0.028 | 1.000 |
| 1.3 | 0.852 | +6.1 | | 0.003 | 0.017 | 1.000 |
| 1.5 | 0.737 | +10.8 | +9.9 | 0.043 | 0.057 | 1.000 |
| 1.7 | 0.540 | +0.8 | | 5.9 | **0.054*** | 1.000* |
| 2.0 | 0.246 | −108.5 | +9.5 | 58.5 | **0.18*** | 0.999* |
| 2.3 | 0.129 | +362 (unconv.) | | 120.1 | **0.46*** | 0.998* |
| 2.5 | 0.099 | +321 (unconv.) | +3.6 | 160.3 | 12.8* | 0.952* |
| 2.8 | 0.078 | +365 (unconv.) | | 210.5 | 34.0* | 0.868* |
| 3.0 | 0.072 | +299 (unconv.) | | 225.5 | 30.7* | 0.882* |

\* 12,000 a.u. of cooling; other one-body + pair entries 3,000 a.u.
Errors are averages over 64 trajectories; one trajectory left in an excited
state adds gap/64 (3–4 mEh for N₂), which is why the spikes in panel b
appear. CCSD(T) at unconverged points changes from run to run (Part 1
reports +346 at 2.3 Å).

## Result: NO and O₂

![NO and O2 Lindblad cooling](figures/lindblad/no_o2_lindblad.png)

**a** NO and **b** O₂: |error| against FCI along the bond (open circles: CCSD
unconverged; grey band: bond lengths where the ROHF start has overlap below
0.001 with the ground state). **c** squared overlap of the start determinant
with the ground state for all three molecules (values below 0.001 drawn at
the axis floor).

Error vs FCI in mEh:

| R (Å) | NO \|⟨HF\|0⟩\|² | NO CCSD(T) | NO Lindblad one-body | NO one-body + pair | O₂ \|⟨HF\|0⟩\|² | O₂ CCSD(T) | O₂ Lindblad one-body | O₂ one-body + pair |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.9 | 0.967 | +0.4 | 0.08 | 0.07 | 0.981 | +0.1 | < 0.001 | < 0.001 |
| 1.0 | 0.953 | +0.7 | 0.10 | 0.10 | 0.971 | +0.2 | < 0.001 | < 0.001 |
| 1.1 | 0.934 | +1.3 | 0.08 | 0.09 | 0.956 | +0.6 | < 0.001 | < 0.001 |
| 1.2 | 0.907 | +2.2 | 0.13 | 0.12 | 0.936 | +1.3 | < 0.001 | < 0.001 |
| 1.3 | 0.864 | +3.6 | 0.15 | 0.14 | 0.910 | +2.9 | < 0.001 | < 0.001 |
| 1.5 | 0.651 | −3.1 | 0.14 | 0.20 | 0.839 | +10.4 | < 0.001 | < 0.001 |
| 1.7 | 0.277 | −66.0 | 0.28 | **0.29*** | 0.714 | +25.9 | < 0.001 | **0.004*** |
| 2.0 | **0** | +114 (unconv.) | 5.5 | 4.6* | 0.380 | +81 (unconv.) | < 0.001 | **0.005*** |
| 2.3 | **0** | +277 (unconv.) | 34.8 | 13.8* | 0.199 | +162 (unconv.) | 0.018 | **0.003*** |
| 2.5 | **0** | +222 (unconv.) | 59.9 | 59.5* | 0.160 | +33.3 | 5.5 | **0.003*** |
| 2.8 | **0** | +219 (unconv.) | 108.3 | 66.5* | **0** | +95.3 | 47.2 | **1.4*** |
| 3.0 | **0** | +262 (unconv.) | 174.7 | 108.6* | **0** | +95.3 | 53.6 | 2.6* |

\* 12,000 a.u. of cooling. "0" means below 10⁻⁵. Ground-state population at
the end of the 12,000 a.u. runs: NO 0.998 / 0.969 / 0.886 / 0.512 / 0.473 /
0.306 and O₂ 1.000 / 1.000 / 1.000 / 1.000 / 0.984 / 0.969 at 1.7 / 2.0 /
2.3 / 2.5 / 2.8 / 3.0 Å.

### Dissociation energy

D_e = E(3.0 Å) − E_min (minimum on this grid), in mEh:

| | FCI | Lindblad one-body + pair | Lindblad one-body | CCSD(T) | HF |
|---|---:|---:|---:|---:|---:|
| N₂ | **238.6** | 269.3 (+31) | 464.1 | 533.7 | 1016.7 |
| NO | **153.5** | 261.9 (+108) | 328.0 | 411.4 | 313.4 |
| O₂ | **147.1** | 149.8 (+2.6) | 200.7 | 239.5 | 462.0 |

CCSD(T) at 3.0 Å is unconverged for N₂ and NO, so its D_e is not meaningful
there. Lindblad's D_e error is exactly its unfinished cooling at 3.0 Å.

## How to read it

- **Near equilibrium it works very well for all three.** Up to 1.5 Å, cooling
  from HF ends below 0.001 to 0.2 mEh from FCI within about 2,500 a.u. —
  one to four orders of magnitude closer than CCSD(T) (which leaves chemical
  accuracy at 1.1–1.3 Å) or SQD, without any variational optimization.
- **Stretched bonds trap one-body cooling.** At N₂ 3.0 Å seven singlet states
  sit 0.2457–0.2468 Ha above the ground state. One-body jumps move population
  among them but almost never down to the ground state: their filtered rate to
  the ground state is 0–0.0035, while their total rate out of these states is
  ≈ 0.096. Transitions *between* the near-degenerate states have ω ≈ 0, which
  the filter suppresses.
- **Pair jumps open the exit.** Electron-pair hops connect the trapped states
  to the ground state directly (rates 0.03–0.10 at N₂ 3.0 Å). With them N₂
  converges to 2.3 Å and O₂ to 3.0 Å (to chemical accuracy up to 2.8 Å).
  The choice of jump operators is the physics, not a detail: bond breaking
  moves electron pairs, and the operators have to as well.
- **Open shell is not simply "harder".** O₂ cools *more easily* than N₂:
  one-body jumps alone reach 2.3 Å, and with pair jumps O₂ is within
  chemical accuracy to 2.8 Å. NO is the hard case: past 1.7 Å even pair jumps
  leave 4.6–109 mEh after 12,000 a.u. NO's gap above the ground level falls
  from 0.045 Ha at 2.0 Å to 0.0004 Ha at 3.0 Å, so many states lie close to
  the ground level; why these operators drain them so slowly has not been
  diagnosed here.
- **Zero overlap: QPE from ROHF fails, Lindblad does not.** For NO from
  2.0 Å and O₂ from 2.8 Å, the ROHF calculation converges to a determinant of
  a different spatial symmetry from the true ground state, so its overlap with
  the ground state is exactly zero by symmetry. QPE started there never
  returns the ground-state energy. The jump operators here do not conserve
  spatial symmetry, so Lindblad cooling crosses into the right symmetry sector
  by itself: for O₂ at 2.8–3.0 Å it reaches 1.4–2.6 mEh from a start with no
  overlap at all. **Caveat:** a chemist would not start QPE from the wrong
  symmetry. At 3.0 Å O₂'s ground state is strongly multi-determinant, but its
  leading determinants each carry about 13 % weight, so starting QPE from one
  of them needs only about eight tries. The zero overlap is a property of the
  ROHF start, not a wall that only Lindblad can cross.

## Is it better than phase estimation here? Not where HF overlap is nonzero

What matters on hardware is the total Hamiltonian-simulation time. As an
order-of-magnitude estimate (constant factors and circuit compilation ignored):

- **QPE from HF:** about π/ε of evolution per run for precision ε = 1.6 mEh,
  repeated 1/|⟨HF|0⟩|² times.
- **Lindblad:** each step's filter integrates over s ∈ [−S, S] with S = 10/b,
  so a step costs ≈ 2S of evolution, times the number of steps T/τ.
- **Hybrid:** 1,000 a.u. of Lindblad cooling, then QPE from the cooled state.

| case | QPE from HF | Lindblad, 12,000 a.u. | hybrid (ground pop. after 1,000 a.u.) |
|---|---:|---:|---:|
| N₂ 2.0 Å | 8.0 × 10³ | 2.5 × 10⁶ | 2.1 × 10⁵ (0.67) |
| N₂ 3.0 Å | 2.7 × 10⁴ | 2.0 × 10⁶ | 1.7 × 10⁵ (0.29) |
| O₂ 2.0 Å | 5.2 × 10³ | 1.3 × 10⁸ | 1.1 × 10⁷ (0.98) |
| O₂ 3.0 Å | impossible (overlap 0) | 1.9 × 10⁹ (3.0 × 10⁸ with b = ε) | 1.6 × 10⁸ (2.5 × 10⁷ with b = ε) (0.87) |

(atomic units of Hamiltonian evolution.)

- **N₂:** HF overlap only falls to 0.072, so QPE needs about 14 tries at 3.0 Å
  — cheap. Lindblad pays ≈ 100 a.u. of evolution per step and needs tens of
  thousands of steps.
- **O₂:** the filter window is the problem. b = gap, and O₂'s gap above the
  ground level shrinks to 10⁻⁴ Ha, so S = 10/gap and the cost per step explode.
  For a chemical-accuracy energy, states closer than ε to the ground state do
  not matter, so **b = max(gap, ε)** is enough; that caps S at 6,250 a.u. and
  cuts the stretched-O₂ cost six-fold (column entries "with b = ε", estimated,
  not re-simulated). It is still far above what QPE would need from a
  symmetry-correct start.
- **Where Lindblad pays off:** when no cheap start state with a usable overlap
  is known — the zero-overlap O₂ points here are a small-molecule example —
  and, in general, large active spaces where 1/|⟨HF|0⟩|² explodes. A classical
  simulation cannot reach that regime.

## Where Lindblad can still improve

1. **Jump operators.** Pair hops turned a stalled N₂ curve into one that
   converges to 2.3 Å. General double excitations, or operators taken from
   the Hamiltonian's own two-body terms, are the next candidates — NO past
   1.7 Å is the test case.
2. **Filter design.** b = max(gap, ε) instead of b = gap, and optimized filters
   with shorter windows (Elman, arXiv:2609.31266), attack the cost per step.
3. **Step size.** Larger τ means fewer steps for the same cooling time, but
   only while √τ·‖K‖ < π/2; normalizing each K so that the largest safe τ can
   be used is a simple gain.
4. **Hybrid use.** A short Lindblad stage to raise the overlap, then QPE — or
   start Lindblad from SQD's subspace state instead of HF.
5. **Early fault tolerance.** Lindblad needs one ancilla and keeps re-cooling
   states that errors excite; QPE needs long coherent circuits. That
   robustness is a separate argument, not tested here (gate-level resource
   estimates: arXiv:2610.08667).

## What this does NOT prove (honest limits)

- **Classical simulation.** The filtered jump K is built exactly from the
  eigendecomposition of H; on a quantum computer it is a sequence of
  Hamiltonian-simulation blocks, whose compilation and errors are not simulated.
- **Frozen core and STO-3G.** A method comparison in one small basis, as in
  Part 1; absolute energies are far from experiment.
- **64 trajectories.** Averages carry sampling noise of about gap/64 per stray
  trajectory; cooling times are noisy for the same reason.
- **Cost model.** The QPE/Lindblad comparison is an order-of-magnitude estimate
  of evolution time, not a gate count.
- **No advantage claim.** Everything here runs on a laptop; the regime where
  Lindblad cooling would beat QPE (exponentially small overlap in a large
  active space) is exactly the one a classical simulation cannot reach.

## Run

```bash
# per molecule: -m n2 | no | o2
python run_lindblad.py -m n2 --jumps one --bonds 0.9,1.0,1.1,1.2,1.3,1.5,1.7,2.0,2.3,2.5,2.8,3.0
                                     # one-body jumps   -> results/lindblad/lindblad_n2_one.csv
python run_lindblad.py -m n2         # one-body + pair, 0.9-1.5 A -> lindblad_n2_one_pair.csv
python run_lindblad.py -m n2 --bonds 1.7,2.0,2.3,2.5,2.8,3.0 --T 12000 --tag long
                                     # longer cooling   -> lindblad_n2_one_pair_long.csv
python plot_lindblad.py              # -> figures/lindblad/n2_lindblad.png, no_o2_lindblad.png
```

(N₂'s `lindblad_n2_one_pair.csv` in this folder also holds 3,000 a.u. runs
from 1.7 Å on; the plot uses the 12,000 a.u. runs wherever they exist.)
Each trace file stores, per bond length, time, mean energy, its standard
error and ground-state population. Runtime per bond length at 12,000 a.u. on
two CPU cores: about 1 minute (O₂), 5 minutes (NO), 7 minutes (N₂); PySCF and
NumPy only, no quantum SDK needed.
