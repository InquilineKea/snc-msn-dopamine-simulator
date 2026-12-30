# Spike to Spine

Fire one dopamine neuron and follow the signal to a single spine on the striatal
cell it talks to. Formerly the SNc-MSN Dopamine Simulator.

[Launch the simulator](https://inquilinekea.github.io/snc-msn-dopamine-simulator/) or open index.html locally.

Explore how a substantia nigra pars compacta (SNc) neuron releases dopamine
and how a striatal medium spiny neuron (MSN) responds through D1 or D2 signaling.

**Written with AI assistance.** The code and this README were produced by an AI
coding assistant on 2026-12-25: 8,133 lines across 44 files arrived in the first
commit at 17:04 local time, with two further commits at 17:29 and 18:38. The
commit history is all under one human name and does not distinguish any
hand-written part, so take the whole of it as assisted work unless you know
otherwise. The human contribution was the specification and the direction. No
result here has been independently checked; `sources/pathway.md` records which
values are measured, calculated or assumed.
Press **+300 pA** to stimulate the SNc
neuron and switch between Spikes and DA. Try Pair + compare to observe changes in
the selected spine. No installation or uploads are needed.

Open [Trace dopamine](https://inquilinekea.github.io/snc-msn-dopamine-simulator/#pulse) to
compare inputs and inspect dopamine quinone inside the terminal. Under
**Oxidation & trapping**, move the source between the cell membrane and
the mitochondrion. Run the same seed with **Uniform source & finite traps**
for a matched control. Scrub the paired trace and move the radial probe.
See [pathway sources and limits](sources/pathway.md).

In [Terminal defenses](https://inquilinekea.github.io/snc-msn-dopamine-simulator/#defense),
compare GR location, mitochondrial repair and two MAO assumptions. Run a
short pair first or compare all 54 matched scenarios. Results are calculated
locally; the four-hour condition is computationally intensive.

[Molecular noise](https://inquilinekea.github.io/snc-msn-dopamine-simulator/#noise) simulates
individual reactions in matched terminals at three active NQO1 fractions.
Inspect the adduct distribution and replay integer matrix counts. The
five-minute preview runs locally. Large ensembles can take several minutes.

[Profiles](https://inquilinekea.github.io/snc-msn-dopamine-simulator/#profiles) compares
two independent histories of each terminal, with and without damage
feedback. Test independent traits or deliberately align unfavorable ranks.

[Vesicle storage](https://inquilinekea.github.io/snc-msn-dopamine-simulator/#containment)
separates VMAT2, DA leakage, proton permeability, pump capacity, coupling
and renewal. Compare starting content with a common-start refill ceiling.

[Individual vesicles](https://inquilinekea.github.io/snc-msn-dopamine-simulator/#lumens)
compares binding and osmotic expansion with brief pores or complete fusion.
Inspect free versus bound dopamine, pH, voltage and each vesicle's history.

[Fusion pores](https://inquilinekea.github.io/snc-msn-dopamine-simulator/#pores) tests
whether changes in pH and ions can mobilize bound dopamine. Compare
individual flickers, calcium-dependent dilation and competing buffers.

[Pulse timing](https://inquilinekea.github.io/snc-msn-dopamine-simulator/#waveforms)
compares sharp and broad release at the same dopamine dose. Follow
diffusion, saturable uptake, D1-D5 occupancy and tagged-spine AMPA retention.

This public edition uses procedurally generated neurons and spine positions, not
specimen reconstructions. The SNc inward pacemaker drive defaults to 0.6x for
this geometry. L3 rest and threshold are model assumptions. All experiment
results are simulated, not patient measurements or medical guidance.

See [microscopy credits, licenses and protein sources](sources/evidence.md).

### Guided reviewer entry

The top experiment dock opens the existing circuit, VMAT2, and NQO1 workspaces and runs the corresponding documented controls only when clicked. See [guided experiments and model-evidence boundaries](review-guide.html), with separate companion [Dopamine Quantum Chemistry](https://inquilinekea.github.io/dopamine-redox-chemistry/) and [NQO1 structural rescue atlas](https://inquilinekea.github.io/nqo1-molecular-rescue-atlas-public/). The public pages distinguish models from reference anatomy and actual biochemical measurements.

### Independent public-edition numerical audit

See the [scientific audit](https://inquilinekea.github.io/snc-msn-dopamine-simulator/scientific-audit.html) for selected source-derived checks, primary physiology citations, model boundaries and the fitted-versus-generated distinction. From the public repository root, run `node audit-check.cjs`; append `--full` for the slower generated-MSN current-step profiles. The harness evaluates the browser globals in source order without requiring absent specimen files. These checks establish numerical consistency only, not biological or clinical validation.

### Recording exports and reproducibility

The live 1 ms ring buffer keeps the latest 10,000 samples. **Export CSV** provides a rectangular, unrounded sample table; **Run JSON** contains matching samples, immutable parameter epochs, initialization and warm-up context, the post-sample RNG state and current probe identifiers. Changing a parameter preserves the previous recorded settings. The JSON is not a full replay archive: it does not retain all manual events, full hidden state, or the separate 0.1 ms capture. Run `node recording-provenance.test.cjs` for the fast ring-buffer, parameter-history and CSV invariants, or `node audit-check.cjs` for model checks.


### Recording comparison bench

[Compare recordings](https://inquilinekea.github.io/snc-msn-dopamine-simulator/recording-comparison.html) by loading two Run JSON exports or comparing two retained epochs of one recording. Select shared numeric readouts, elapsed epoch or absolute clock alignment, and inspect signed contrasts with gaps preserved. Local probe/contact mismatches mask differences. The built-in example runs the actual public model twice from identical initial state (no background drive, B receives a burst command after 100 ms). Independently uploaded observations are not automatically controlled experiments. No files leave the browser. `node run-compare.test.cjs` validates alignment, gaps, provenance and malformed samples.
