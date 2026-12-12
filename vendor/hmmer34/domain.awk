# HMMER 3.4 also supports protein searches. A null work matrix in the trace
# ensemble means that the caller obtains its bias from an envelope rescore.
/^[[:space:]]*region_trace_ensemble\(ddef, om,/ {
    calls += sub(/, bck,/, ", long_target ? NULL : bck,")
}
/^[[:space:]]*esl_vec_FSet\(ddef->n2sc\+ireg,/ { print "  if (wrk)"; sub(/^/, "  "); init++ }
/^[[:space:]]*p7_Null2_ByTrace\(/ { print "          if (!wrk) continue;"; trace++ }
/^[[:space:]]*for \(; pos <= Lr;/ { print "      if (wrk)"; sub(/^/, "  "); tail++ }
/^[[:space:]]*for \(pos = ireg; pos <= jreg; pos\+\+\)/ { print "  if (wrk)"; sub(/^/, "  "); logs++ }
# Only these two envelope scores go directly to the rolling domain
# Backward pass. Stochastic traceback still requires a full matrix.
/^[[:space:]]*p7_Forward[[:space:]]*\(.*,[[:space:]]*\&envsc\);/ {
    sub(/p7_Forward/, "(long_target ? rt_domain_forward : p7_Forward)"); envelopes++
}
/^[[:space:]]*p7_Forward[[:space:]]*\(.*,[[:space:]]*\&domcorrection\);/ {
    sub(/p7_Forward/, "p7_ForwardParser"); rolling++
}
{ print }
END {
    if (calls != 1 || init != 1 || trace != 1 || tail != 1 || logs != 1 || rolling != 1 || envelopes != 2) exit 1
}
