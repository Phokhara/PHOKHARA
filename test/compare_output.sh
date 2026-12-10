#!/bin/sh
#==============================================================
# Compare two PHOKHARA output files (phokhara.out).
#
#   compare_output.sh [-t tolerance] reference.out new.out
#
# The header (input parameters, notices and warnings) is
# skipped: the comparison starts at the first line made only of
# numbers, which is the label of the first histogram. From there
# to the end of the file (histograms, event counts, cross
# sections) both files are split into whitespace-separated
# tokens, which must agree one by one:
#   - numbers a, b agree if |a - b| <= tolerance * max(|a|,|b|)
#     (default tolerance 1e-8);
#   - any other token must be identical.
# Two files without such a numeric part (for example a run that
# PHOKHARA rejects at start-up and leaves phokhara.out empty)
# agree.
#
# Exit status: 0 if the files agree, 1 if they differ, 2 on a
# usage error. Differences are listed on standard output.
#==============================================================

TOL=1e-8
if [ "$1" = "-t" ]; then
   TOL=$2
   shift 2
fi
if [ $# -ne 2 ]; then
   echo "Usage: $0 [-t tolerance] reference.out new.out" >&2
   exit 2
fi
for f in "$1" "$2"; do
   if [ ! -r "$f" ]; then
      echo "$0: cannot read <$f>" >&2
      exit 2
   fi
done

awk -v tol="$TOL" -v maxreport=10 -v ref="$1" -v new="$2" '
function isnum(s) {
   return s ~ /^[-+]?([0-9]+[.]?[0-9]*|[.][0-9]+)([EeDd][-+]?[0-9]+)?$/
}
function tonum(s) {
   gsub(/[Dd]/, "E", s)
   return s + 0
}
function abs(x) { return x < 0 ? -x : x }
function report(msg) {
   nbad++
   if (nbad <= maxreport) print msg
}
function readfile(fname, f,    l, nf, w, i, data, lineno) {
   data = 0; lineno = 0; n[f] = 0
   while ((getline l < fname) > 0) {
      lineno++
      nf = split(l, w)
      if (!data) {
         # first line made only of numbers: start of the data part
         if (nf == 0) continue
         for (i = 1; i <= nf; i++) if (!isnum(w[i])) break
         if (i <= nf) continue
         data = 1
      }
      for (i = 1; i <= nf; i++) {
         n[f]++
         tok[f, n[f]] = w[i]
         line[f, n[f]] = lineno
      }
   }
   close(fname)
}
BEGIN {
   readfile(ref, 1)
   readfile(new, 2)
   nbad = 0
   m = n[1] < n[2] ? n[1] : n[2]
   for (k = 1; k <= m; k++) {
      a = tok[1, k]; b = tok[2, k]
      where = "line " line[1, k] " (reference) / " line[2, k] " (new)"
      if (isnum(a) && isnum(b)) {
         x = tonum(a); y = tonum(b)
         scale = abs(x) > abs(y) ? abs(x) : abs(y)
         if (abs(x - y) > tol * scale)
            report(where ": " a " vs " b ", relative difference " abs(x - y) / scale)
      } else if (a != b) {
         report(where ": \"" a "\" vs \"" b "\"")
      }
   }
   if (n[1] != n[2])
      report("different length of the data part: " n[1] + 0 " tokens (reference) vs " n[2] + 0 " tokens (new)")
   if (nbad > maxreport)
      print "... " nbad - maxreport " more differences not shown"
   if (nbad > 0) {
      print nbad " difference(s) above relative tolerance " tol
      exit 1
   }
   exit 0
}
'
