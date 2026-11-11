# Native phangorn work counters

The 500-tip HKY85 seed-17 workload makes 2,988 native quartet sweeps,
68,285 likelihood-point calls, 51,855 first-derivative calls, and 14,940
final variance calls. The unmodified reference has exactly the same Newick,
likelihood, fitted frequencies, and exchangeabilities. Counters are diagnostic;
the instrumented run overlaps regression testing and its runtime is not evidence.

The earlier R-level trace records 2,982 quartet alternatives across three scans.
Native sweep counts are a different quantity. These numbers do not establish
that reduced accuracy explains the performance gap. ToyTree combines objective
and two derivatives in each point evaluation, whereas these C counters separate
those operations; directly comparing their sum would be misleading.

Instrumentation was confined to a temporary copy of phangorn 2.12.1 ml.c, with
its copyright and GPL header retained. All native ml.c entry points must be
redirected together because they share likelihood storage. The temporary R
process rewrites namespace calls to explicit pointers and invokes the rewritten
namespace pml/optim.pml functions. Merely loading the DLL gives zero counts;
redirecting only part of the calls can crash the isolated R process. Installed
phangorn was not modified. The saved driver documents the successful routing.
