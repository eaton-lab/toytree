"""Create a temporary instrumented copy of phangorn ml.c; never edit the install.

Usage: python instrument.py /path/to/phangorn/src/ml.c /tmp/phangorn-counts
Then: R CMD SHLIB /tmp/phangorn-counts/ml.c -o /tmp/phangorn-counts/instrumented.so -lblas
The saved profile.R currently uses that temporary library path.
"""
from pathlib import Path
import sys

source, target = map(Path, sys.argv[1:])
target.mkdir(exist_ok=True)
s = source.read_text()
s = s.replace('static double *LL;', '''static long counter_f=0, counter_df=0, counter_d2f=0, counter_q=0;
static int quartet_depth=0;
SEXP quartet_counts(void) {
    SEXP ans=PROTECT(allocVector(REALSXP,4));
    REAL(ans)[0]=counter_q; REAL(ans)[1]=counter_f;
    REAL(ans)[2]=counter_df; REAL(ans)[3]=counter_d2f;
    UNPROTECT(1); return ans;
}
static double *LL;''')
for name, counter in [('NR_f','counter_f'),('NR_df','counter_df'),('NR_d2f','counter_d2f')]:
    start = s.index('void ' + name + '(')
    brace = s.index('{', start)
    s = s[:brace+1] + f'\n    if(quartet_depth) {counter}++;' + s[brace+1:]
start = s.index('SEXP optQrtt(')
brace = s.index('{', start)
s = s[:brace+1] + '\n    quartet_depth++; counter_q++;' + s[brace+1:]
end = s.index('return(RESULT);', brace)
s = s[:end] + 'quartet_depth--;\n    ' + s[end:]
(target / 'ml.c').write_text(s)
