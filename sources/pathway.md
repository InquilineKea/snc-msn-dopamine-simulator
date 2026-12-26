# Trace dopamine: sources and model boundaries (1.2.0)

This is a numerical experiment, not a validated biological preparation or a
prediction about a person. It takes four independent copies of the selected
circuit, not four different animals. Live playback and Pair + compare retain
the original effective-unit terminal. Trace dopamine replaces that terminal;
it never adds its release to a legacy dopamine floor.

## What is measured, calculated or assumed

* [Lean branch, 03b7759](https://github.com/InquilineKea/dopamine-lab/tree/03b7759f9185ed35e3bc0b3f18b71fc594846eb8/dopamine-lean):
  initial concentrations, parameter values and their upstream evidence labels
  from data/params.json. These include estimates (notably ALDH) and fitted
  values. "Measured" in the inspector is the source's designation; the
  species, tissues and protocols vary. See [Best et al. 2009](https://doi.org/10.1186/1742-4682-6-21).
  With tonic background off, the 2 nM starting extracellular concentration
  is derived, not a recording.
* The archived Lean 4.14.0 build reports six modules and a separate axiom
  check of 21 declarations. The archived verification.json labels 19 rows
  Lean and 10 numerical. These are NOT tests of this port. The formal
  statements use an abstract ordered field, not JavaScript Float64.
  Examples include Michaelis-Menten bounds, the substrate-inhibition
  reflection identity, nonnegative rates on the physical domain and
  TH/pterin derivative stoichiometry. The reported pool identity regroups
  terms, not actual derivatives. The positive-rate step result does not
  cover zero rates, the full continuous flow or this split integrator.
* [Dopamine Lab, befc658](https://github.com/InquilineKea/dopamine-lab/tree/befc658245b2d9b208db178d16963587fa6d6e1f/src):
  transport anchors, damage routes and reduced signaling. This is not a
  reproduction of its whole spatial neuron or long pairing protocol.
  [Rice & Cragg 2008](https://pmc.ncbi.nlm.nih.gov/articles/PMC2879278/)
  and [Dreyer et al. 2010](https://www.jneurosci.org/content/30/42/14273)
  motivate different transport and quantal examples. They are not
  interchangeable experimental estimates.
* [Detox QC, 7a75213](https://github.com/InquilineKea/da-detox-qc/blob/7a75213ec2f29c4a6390126fad25746f40dff38b/scripts/network.py):
  optional DAQ competition uses pH-scaled cysteine, GSH, protein cysteine,
  lysine, ascorbate and cyclization hazards. Free cysteine and GSH are
  dynamic. Divide molar second-order constants by 1e6 for micromolar
  concentrations. Relative-rate estimates, pool sizes and pKa assumptions
  are not fitted intracellular kinetics. No DFT energy becomes a rate.
  [Redox reaction map, b0bb936](https://github.com/InquilineKea/dopamine-redox-chemistry/tree/b0bb9364e0fd0cf0099168858840fb5f058eb540/src/analysis/nqo1-loss)
  motivates separately tracking reduction and reoxidation, not converting its
  dimensionless clock to seconds.

## Transfer ledger and timing

Time in the terminal is seconds. Pools are micromolar equivalents in a
reference tissue volume. Extracellular concentration is extracellular
amount divided by the volume fraction and is displayed in nM. The Best
profile uses equal effective volumes, DAT 2.222222 uM/s and Km 0.2 uM.
The striatal alternative uses fraction 0.21, DAT 4.1 uM/s and Km 0.21 uM.
The latter is a hybrid with the same TH and downstream model, not a fit.
Continuous mode uses the corresponding fractional release coefficient.
Quantal modes instead use the explicitly chosen packet size and probability.

The TH substrate-inhibition law includes cytosolic competition and D2
feedback. BH4 and BH2 transfer the same extent as TH and recycling. VMAT2,
leak, AADC, MAO-A/B, ALDH, COMT, 3-MT and HVA transfers debit the donor.
The reduced model omits reverse DAT, exogenous L-DOPA and separate somatic
transport. Terminal preconditioning uses 5 ms updates and a prescribed
4 Hz expectation, not a replay of axonal events. In the experiment, only
propagated spikes drive release. Source cell electrical/ionic states carry
over; the selected receptor pools and terminal start afresh. Local signaling
settles for 10 s at fixed initial DA, not necessarily equilibrium.

The passive label marks all L-DOPA formed by TH from trial onset. Each
outgoing flux carries the donor's label fraction. Cumulative release counts
re-release, not unique molecules. DA-equivalent conservation includes
L-DOPA, metabolites, DAQ, aminochrome, leukoaminochrome, retained quinone
and aldehyde adducts and exports. The peroxide damage proxy is not another
DA pool. Repair removes adducts to the export ledger. DOPAL and quinone
adduction, peroxide production, GSH and NADPH recovery, ATP and the six-hour
repair half-life are illustrative. The switchable ATP feedback divides
respiratory supply by 1 + burden (scaled to 1 uM equivalent); it affects
the gradient and subsequent packaging, not instantaneous spike creation.
The QC branch uses a frozen competing hazard with a constant source so
the fastest reaction need not be resolved by explicit Euler steps.

## Turnover and substrate competition

The initial GSH pool is 2 mM times its reserve setting. A rat whole-brain
[tracer experiment](https://pmc.ncbi.nlm.nih.gov/articles/PMC1513183/)
estimated a 13 +/- 2 h time constant and 0.06 +/- 0.02 umol/g/h at a
different pool size. The model transfers the time constant, not the
absolute flux or a half-life. Basal loss is GSH/tau. At 50 uM free
cysteine the default GCL + GS synthesis rate equals initial GSH/tau.
At other concentrations it scales with Cys/(Km+Cys), normalized at 50 uM,
with a separate synthesis multiplier. Km is 100-300 uM
([review](https://doi.org/10.1016/j.ab.2016.12.022)). The 50 uM starting
value is a [chemistry reference](https://doi.org/10.3390/ijms21176080),
not a direct measurement at the bouton. The adjustable cysteine import
cap of 0.055 uM/s is an assumption, not inferred transporter kinetics.
Import replaces missing free cysteine. Synthesis cannot exceed available
cysteine or the deficit in GSH + 2 GSSG. Each new GSH costs two ATP.
Trace dopamine reports this demand separately, not as a second debit to
the phenomenological ATP percentage. The spatial terminal uses an explicit
ATP budget. GPx and GR exchange two GSH with one GSSG. GR spends one NADPH;
GS-DA and GS-aminochrome export each remove one GSH permanently.

DAQ reduction returns DA. Cyclization feeds leukoaminochrome; its oxidation
feeds aminochrome, which can itself be reduced to leukoaminochrome. See the
[NQO1 review](https://pmc.ncbi.nlm.nih.gov/articles/PMC8027776/) and
[GSTM2 conjugation experiments](https://doi.org/10.1042/bj3240025).
Direct DAQ and aminochrome reduction share a competitive enzyme denominator,
one Vmax budget and one NADPH per turnover, with no GSH requirement.
The model uses a 0.15/s DAQ cyclization reference and 0.06/min aminochrome
rearrangement ([source](https://pmc.ncbi.nlm.nih.gov/articles/PMC4833033/));
these are condition-dependent. Rearrangement exits the modeled pools; it is
not a claim of harmless disposal. The 0.03/s leuko reoxidation, 0.05/s
GSTM2 trapping at 2 mM GSH, 0.2 uM/s WT Vmax, 1 uM apparent Km and relative
DAQ affinity are scenarios, not identified neuronal kinetics. A fixed
active fraction overrides variant/FAD/NRF2 scaling in this assay only.
The modeled one-electron cycle costs half a NADPH per turn and returns
the carbon to its starting pool. Ascorbate is externally buffered.

## Intracellular oxidative microdomains

This is a radial model of **one mitochondrion-containing terminal**, not
a reconstruction. [Immuno-EM of striatal dopamine terminals](https://www.nature.com/articles/ncomms6244/figures/2)
shows heterogeneous mitochondria. [Van Laar et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC2759724/)
identified dopamine-modified proteins in isolated rat brain mitochondria
and cultured cells. Neither study measures a spatial oxidation rate in a
living bouton. Mitochondrial capture here means binding at an effective
cytosol-facing boundary, not mitochondrial entry or loss of respiration.
[Aminochrome reduction by NQO1 in a cell model](https://pmc.ncbi.nlm.nih.gov/articles/PMC4833033/)
does not establish local enzyme abundance. [Rodent immunohistochemistry](https://doi.org/10.1002/cne.20048)
did not detect neuronal NQO1. Test zero activity as well as nonzero
scenarios. None of the enzyme distributions or fixed fractions are
measurements in humans with P187S.

The cytosolic interval from radius 150 to 350 nm is divided into 20 shells.
The solver advances free DAQ, Q, by backward Euler finite volumes:

```
dQ/dt = D/r^2 * d/dr(r^2 dQ/dr) + s_bulk - k(r) Q
```

Shell weights are differences of cubed radii divided by the whole annulus
difference. The weights partition the caller's existing reference volume,
not extra carbon pools. Equal and opposite face fluxes use the spherical
area at each interface. The inner face has an imposed source minus a
protein-thiol sink (Robin condition); the outer face has an imposed source.
Both include half-cell diffusion resistance. No DAQ escapes through either
membrane. Source bias +0.6 puts 60% of **already debited** dopamine oxidation
at the mitochondrial face and 40% in the bulk. Negative bias moves the
localized fraction to the cell membrane. This is not an extra ROS source.
The DAQ diffusivity of 206 um^2/s is an assumed reference, not measured
intracellular transport. The field integrates expected exposure, not
individual molecular trajectories. At pM concentrations the expected
instantaneous count in a bouton can be far below one molecule.

The spatial options start with 100 uM equivalents of finite immobilized
protein thiols. At the default, 25% are at the mitochondrial boundary.
At uniform concentration the initial integrated hazard matches the original
thiol branch. Accessible sites are debited on binding and do not regenerate
in this experiment. Lysine and aminochrome adduction remain separate.
The surface and bulk capture counters are cumulative, not a second damage
term. The aggregate damaged-protein pool can still undergo repair.
Local NQO1 capacity in the inner 40 nm is scaled relative to the rest
and then volume-normalized to preserve total Vmax. DAQ uses local frozen
hazards; aminochrome sees the averaged enzyme coefficient and the remaining
turnover and NADPH budgets. Substrate caps return unreacted DAQ to the
field. GSH, free cysteine, NADPH, aminochrome, leukoaminochrome and the
passive tracer fraction remain shared. No angular gradients, organelle
motion or membrane transport of quinones are resolved.

**Uniform source & finite traps** removes all spatial bias without changing
the numerical method or site inventory. **Well mixed** restores the earlier
analytic DAQ integration and a nondepleting protein hazard; differences from
that option alone cannot be attributed to localization. The map before a
run uses an independent 20 ms unit-flux challenge. After the run, the map
shows the paired arm at the scrubbed time. A white ring marks the probe,
the dashed line is the volume mean, and the shaded band spans 40 nm. DAQ
values at the two faces are separate from shell-center values. CSV retains
uM units; the display uses pM. A dash denotes an undefined ratio.

## Quanta, space and the voltage probe

The panel starts with 10.2 nM of sustained extracellular dopamine, a rat
anterior striatal [no-net-flux estimate](https://pubmed.ncbi.nlm.nih.gov/1279321/).
The 2.5-15 nM range reflects [method-specific estimates](https://pmc.ncbi.nlm.nih.gov/articles/PMC7885180/),
not a universal physiological range. For bath B, the simulated axon starts
with zero excess x. A constant external source balances removal U(B).
Receptors and autoreceptors see B+x, and the tracked pool loses
U(B+x)-U(B), not U(x). This holds for DAT, COMT and first-order loss.
The external population's matched source and sink are logged as ambient
turnover, not counted as the selected projection's release or recycling.
Changing DAT while holding B fixed also changes this background source.
The no-background option reproduces the isolated initial condition.
P99.5/P50 uses nearest-rank 1 ms samples before the probe, even when
continuous-mode chart rows are decimated. A zero median gives no ratio.

The model samples a 9 x 9 x 9 um cube at 1 um resolution. One uM in
one cubic micrometer corresponds to about 602.2 molecules. 76 sites
approximate 0.104 sites/um^3. One site is at the center, others are
illustrative fixed voxel locations. All are driven by the same projection,
not independent neurons. The probe is displaced from the central site along
+x; another site may be closer. Exported voxel index = x + 9*y + 81*z,
zero-based. The map shows z = 4, not a projection of all release events.

There is one seeded Bernoulli attempt per site per arrival, not one per
millisecond of calcium decay. Probability is the selected base times the
Ca-channel, fusion, availability and D2 factors, capped at one. Filling
scales the packet from 0 to its chosen maximum at 81 uM vesicular store;
no fractional or unfunded packet fires. The common random stream is indexed
by arrival and site. An altered spike train or feedback can change outcomes.
One seed illustrates one realization, not a population estimate.

The spatial solver applies equal and opposite finite-volume face fluxes
with reflecting boundaries, D* = 763/lambda^2 um^2/s, 4 or more explicit
substeps per millisecond satisfying the 3D stability bound. Local saturable
DAT, COMT and first-order loss use frozen competing rates. Transported and
removed label follows the same operations. The mixed alternative skips
spatial diffusion and uses one concentration in the same total volume.
This small closed domain and 1 ms sampling cannot resolve the synaptic cleft
or submillisecond nanodomains. Local DA drives only the selected contact;
whole-cell modulation and presynaptic feedback see the extracellular mean.

The contact cascade follows [Urakubo et al.](https://doi.org/10.1371/journal.pcbi.1008078)
and the Lab reduction: calcium priming, AC1, cAMP, PKA, DARPP-32 Thr34/75,
PP1, CaMKII Thr286, GluA1 Ser831/845 and a D2 endocannabinoid branch.
The D1/D2 half-occupancy parameters (1/0.01 uM) are not cAMP EC50s.
Local calcium gain, receptor kinetics and trafficking are assumptions.
The receptor states affect the actual next synaptic conductance. Test
voltage is the largest positive difference from an unprobed clone over
50 ms, including any spikes, not a guaranteed subthreshold EPSP. The cue
delay sweeps stimulus onset, not a hard-coded learning window.

In the D1 assay only, calcium and CaMKII set a slow local tag. Coincident
AC1, above-reference D1 occupancy and PKA drive a translation signal.
New protein is allocated to a finite captured scaffold or lost to turnover.
The scaffold increases slot availability and slows AMPA unbinding; AMPA
still moves between the existing receptor pools. The capture-off switch
leaves acute trafficking intact. The 120/90 min tag/protein windows come
from [hippocampal spines](https://pmc.ncbi.nlm.nih.gov/articles/PMC3032443/),
modeled as about 95% decay times. Translation and capture time constants
(90 and 120 s), scaffold lifetime (7200 s), and effect sizes are assumed.
These are not measured D1 protein lifetimes. The model does not simulate
protein sharing between spines. An isolated copy follows the selected
spine for 10 and 30 min without a test pulse, at pretrial DA and fixed
resource supply. The reported interaction is paired minus train minus
cue plus rest, in percentage points of initial anchored AMPA. It is
not an EPSC or a validated measure of learning.

## Geometry and redistribution

[Spine neck tortuosity, 8699886](https://github.com/InquilineKea/spine-neck-tortuosity/tree/8699886f1ffc158e135e22d46674de12946241ab)
via the Lab's derived spine table. H01: Shapson-Coe et al.,
[Science 2024](https://doi.org/10.1126/science.adk4858),
[H01 release](https://h01-release.storage.googleapis.com/landing.html),
[CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
451 selected human temporal cortex measurements are rounded, transformed
and associated with computed calcium outcomes. The research library also
includes 525 [MICrONS mouse visual cortex](https://www.microns-explorer.org/citation-policy)
derived rows; the public builder excludes those rows. Neither is an MSN
sample. Neck path length, mean/minimum diameter, tortuosity, integral ds/A
and equal-volume head diameter derive from geometry. Resistance assumes
1.5 ohm m times the integral in 1/um. Decay and escape are model outputs,
not measurements; calcium removed from the head enters shaft or extracellular
space. Individual voxel masks and traced cell files are not included here.

## Dopamine Lab license

MIT License

Copyright (c) 2026

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.
