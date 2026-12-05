"""Same-candidate, same-model common-scope comparison experiment.

Only comparison scores change. Final topology edits, pairwise conflicts and
full-likelihood rollback use B's frozen patches and rules. Common-scope branch
fits are nuisance parameters for comparison, not competing overlapping writes.
"""
from pathlib import Path
import time

from marker_spr import load_graph,export_graph,patch_edges
from marker_pooled import split_sequences,conflict_components
from _marker_refine import scope_fixed,refine


def infer_common_scope(labels,sequences,ranges,split,initial,frozen,output_dir,threads=128,sweeps=2):
    start=time.perf_counter();folder=Path(output_dir);folder.mkdir(exist_ok=False)
    a,b,ids,n,pi=split_sequences(sequences,ranges,split)
    leaves,edges=load_graph(initial,labels)
    candidates=frozen['candidates']
    if [r['candidate_id'] for r in candidates]!=list(range(len(candidates))):
        raise ValueError('Fixed consecutive candidate identities required')
    groups=conflict_components(candidates)
    assert groups==frozen['conflict_components']
    scores=scope_fixed(a,b,leaves,edges,pi,[r['descriptor'] for r in candidates],groups,sweeps,threads)
    assert [r['candidate_id'] for r in scores['candidates']]==list(range(len(candidates)))
    order=sorted(range(len(candidates)),key=lambda i:(-scores['candidates'][i]['propose_gain'],i))
    used=set();compatible=[];decisions=[]
    for i in order:
        row=scores['candidates'][i]
        eligible=row['propose_gain']>1 and row['propose_gain']+row['check_gain']>1
        blockers=[j for j in compatible if j in candidates[i]['conflicts']]
        decisions.append(dict(candidate_id=i,eligible=eligible,blockers=blockers))
        if eligible and not blockers:
            assert not used.intersection(candidates[i]['touched_nodes'])
            compatible.append(i);used.update(candidates[i]['touched_nodes'])
    before_a=frozen['initial_propose_ll'];before_b=frozen['initial_check_ll']
    count=len(compatible);attempts=[];selected=[];final_edges=edges;after_a=before_a;after_b=before_b
    while count:
        trial=edges
        for i in compatible[:count]:trial=patch_edges(trial,candidates[i]['after_patch'])
        got_a=refine(a,leaves,trial,pi,threads,0,1)['initial_log_likelihood']
        got_b=refine(b,leaves,trial,pi,threads,0,1)['initial_log_likelihood']
        attempts.append(dict(count=count,propose_ll=got_a,check_ll=got_b))
        if got_a+got_b>before_a+before_b+1e-4:
            selected=compatible[:count];final_edges=trial;after_a=got_a;after_b=got_b;break
        count//=2
    export_graph(labels,leaves,final_edges,folder/'tree.nwk')
    result=dict(tree=str(folder/'tree.nwk'),candidates=scores['candidates'],groups=scores['groups'],
                ranked_candidate_ids=order,accepted_candidate_ids=selected,decisions=decisions,
                compatible_candidate_ids=compatible,full_likelihood_attempts=attempts,
                initial_propose_ll=before_a,initial_check_ll=before_b,
                final_propose_ll=after_a,final_check_ll=after_b,
                inference_seconds=time.perf_counter()-start,native_scope_seconds=scores['native_seconds'],
                fit_seconds=scores['fit_seconds'],message_seconds=scores['message_seconds'],
                candidate_set_unchanged=True,conflict_graph_unchanged=True,
                selection_patch_source='Frozen B local patches; common-scope lengths are for comparison only',
                optimization='Same two edge-ID-ordered sweeps on proposal markers per component baseline/alternative; '
                             'checking markers score frozen proposal-fitted lengths',
                reference_used=False,production_defaults_unchanged=True,
                timing_scope='Frozen B candidates + cached alignment + DNJ start to re-scored tree; '
                             'EXCLUDES candidate generation and FASTA processing')
    return result
