# Trace dopamine: sources and model boundaries (1.0.0)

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
  The 2 nM starting extracellular concentration is derived, not a recording.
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
  lysine, ascorbate and cyclization hazards, with fixed background pools
  except GSH. Divide molar second-order constants by 1e6 for micromolar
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

## Quanta, space and the voltage probe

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
