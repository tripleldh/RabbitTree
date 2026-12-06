"""Protected old NNI shortlist + fixed SPR additions, archived pooled rule."""
from collections import Counter
from pathlib import Path
import time

from marker_crosscheck import validate_ranges
from marker_spr import load_graph, export_graph, patch_edges
from _marker_refine import pooled_fixed


def split_sequences(sequences,ranges,split):
    validate_ranges(ranges,len(sequences[0]))
    a,b=set(split['propose']),set(split['check'])
    if a&b or a|b!={r['gene'] for r in ranges}:
        raise ValueError('Disjoint complete frozen marker partition required')
    def extract(genes):
        rs=[r for r in ranges if r['gene'] in genes]
        return ([''.join(s[r['start']:r['stop']] for r in rs) for s in sequences],
                [i for i,r in enumerate(rs) for _ in range(r['stop']-r['start'])],len(rs))
    aa,_,_=extract(a);bb,ids,n=extract(b)
    counts=Counter(''.join(aa).upper());total=sum(counts[c] for c in 'ACGT')
    if not total:raise ValueError('No proposal DNA')
    return aa,bb,ids,n,[(counts[c]+.5)/(total+2) for c in 'ACGT']


def conflict_components(candidates):
    seen=set();components=[]
    for row in candidates:
        first=row['candidate_id']
        if first in seen:continue
        seen.add(first);group=[];stack=[first]
        while stack:
            i=stack.pop();group.append(i)
            for j in candidates[i]['conflicts']:
                if j not in seen:seen.add(j);stack.append(j)
        components.append(sorted(group))
    return components


def infer_fixed(labels,sequences,ranges,split,initial,specs,output_dir,threads=128,
                *, export_candidates=True):
    start=time.perf_counter();folder=Path(output_dir);folder.mkdir(exist_ok=False)
    a,b,ids,count,pi=split_sequences(sequences,ranges,split)
    leaves,edges=load_graph(initial,labels)
    result=pooled_fixed(a,b,leaves,edges,pi,specs,ids,count,threads)
    export_graph(labels,leaves,result.pop('edges'),folder/'tree.nwk')
    inference=time.perf_counter()-start
    if export_candidates:
        (folder/'candidates').mkdir()
        for r in result['candidates']:
            path=folder/'candidates'/('%03d.nwk'%r['candidate_id'])
            export_graph(labels,leaves,patch_edges(edges,r['after_patch']),path)
            r['tree']=str(path)
    result.update(tree=str(folder/'tree.nwk'),inference_seconds=inference,
                  diagnostic_export_seconds=time.perf_counter()-start-inference,
                  frequencies=pi,conflict_components=conflict_components(result['candidates']),
                  leaves=len(labels),columns=len(sequences[0]),reference_used=False,
                  rules='Proposal-panel fits and descending proposal gain; proposal gain > 1 and '
                        'combined gain > 1; old conflict rule; full combined-LL rollback',
                  timing_scope='Frozen candidates + cached alignment + DNJ start to re-scored tree; '
                               'EXCLUDES candidate generation and FASTA processing',
                  production_defaults_unchanged=True)
    return result
