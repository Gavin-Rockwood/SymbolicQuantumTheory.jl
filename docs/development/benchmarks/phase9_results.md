# Phase 9 performance comparison

Measured 2026-12-10 using Julia 1.13.2 on Darwin arm64 and the same local
depot for both revisions. The baseline is the pre-move working source snapshot,
including scalar quantum expressions. The final snapshot includes the new
named-basis capability. Both used the same [benchmark script](phase9.jl), inputs,
and resource budgets. The order was baseline then final in round 1 and final
then baseline in round 2.

Each warm operation had two warmup invocations and nine timed batches, with a
GC collection outside each timed sample. Table entries are median ms per
invocation, the third–seventh sample range in brackets, and median allocated
bytes per invocation. Batches contain 20 basis rewrites, 10 ordered expansions,
10 finite realizations, 15 weighted-section operations, or 1 rational frame
expansion.

| Operation | Baseline, round 1 | Final, round 1 | Baseline, round 2 | Final, round 2 |
| --- | ---: | ---: | ---: | ---: |
| Basis rewrite | 0.2226 [0.2212–0.2349], 504153 | 0.2296 [0.2182–0.2327], 503977 | 0.2195 [0.2168–0.2226], 504153 | 0.2266 [0.2222–0.2527], 503977 |
| Ordered fourth power | 15.9382 [15.8214–16.1831], 25784944 | 16.0267 [15.8962–16.5132], 26070864 | 16.1917 [16.0067–16.2774], 25784944 | 16.0016 [15.6514–16.0851], 25499248 |
| Finite realization | 0.1325 [0.1310–0.1341], 226976 | 0.1032 [0.1014–0.1043], 176160 | 0.1348 [0.1343–0.1380], 226976 | 0.1209 [0.1168–0.1226], 201568 |
| Weighted section | 0.0071 [0.0070–0.0074], 7632 | 0.0071 [0.0070–0.0073], 7632 | 0.0067 [0.0067–0.0069], 7632 | 0.0072 [0.0067–0.0079], 7632 |
| Rational frame | 8.6692 [8.4368–8.8947], 11622424 | 8.9896 [8.8662–9.0782], 11622424 | 8.8302 [8.7241–9.0169], 11622424 | 8.9625 [8.8414–9.1283], 11626416 |

Package loading was measured separately in each fresh process with a warm
precompile cache, excluding Julia startup. Baseline to final was 1.0341 s /
109001360 bytes to 1.0262 s / 109036400 bytes in round 1, and 1.0465 s /
109001360 bytes to 1.0283 s / 108917872 bytes in round 2. These are individual
load samples, not medians.

The warmed basis rewrite medians were about 3% higher, with overlapping middle
ranges and essentially unchanged allocated bytes. Rational frame medians were
1.5–3.7% higher with overlapping middle ranges and nearly identical allocations.
Ordered expansion moved in both directions, and the weighted-section difference
was sub-microsecond with identical allocations. Finite realization was faster
in both samples, but the magnitude and allocations varied between rounds.
These local measurements did not identify a material regression on the
sampled paths. They do not characterize cold precompilation, long-running
workloads, or other machines.
