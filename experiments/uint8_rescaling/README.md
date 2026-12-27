# E5 uint8 rescaling pilot

The accepted review bundle is `e5_uint8_pilot_v2`. It contains the frozen
configuration, per-pair metrics, aggregate summaries, block-influence and
reference-margin diagnostics, native-equivalence verification and resume check
for 12 independent E5 blocks, 72 image pairs and 360 tracking runs.

See [the full report](../../docs/lk_uint8_rescaling_pilot.md) for the design,
results and limitations. Source selection uses the first two block identifiers
in each of six existing E5 rainfall environments, beta 2.7 and amplitude 0.75;
no new random fields or outcome-based case selection are used.

The numerical archive, copied source snapshots, input arrays and point payloads
remain external at
`~/data/alan/psteps_advect_data/runs/paper/lk_rescaling/e5_uint8_pilot_v2/`.
The bundle can be reviewed without raw arrays; numerical replay requires the
recorded E5 parent inputs and Python environment.

Development v1 used a -0.1 dBR lower bound that flattened native E5 negative
texture. It is retained externally as a superseded clipping diagnostic and
is excluded from this bundle. Accepted fixed mappings use a -25 dBR lower
bound established from an input-only range audit, with upper bounds 20, 30
and 40 dBR. Both evolving and transport-only pairs retain their original
tracking images, masks, detector coordinates, LK settings and outlier rules.

The pilot identifies promising scaling sensitivity, especially for median
and fast evolution, with important severe-error exceptions. It does not
select an operational mapping, establish an evolution-specific error
amplification mechanism or precisely estimate rare-error probabilities.
