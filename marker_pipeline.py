"""Experimental FASTA -> positional DNA search -> fixed-profile MSA -> DNJ.

The bundled bacterial DNA library is reusable. Each invocation scans the input
assemblies to obtain fresh marker hits and alignments.
Seed windows are candidates, not accepted marker calls. Missing window hits
and hits touching a window boundary trigger full-contig profile-search fallback.
This prefilter is heuristic: retaining a hit does not prove that an unseeded
second copy cannot exist. Compare calls as well as tree quality before adoption.
"""
import argparse
import resource
from collections import Counter, defaultdict
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess
import sys
import threading
import time

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import dijkstra

from dna_distance import pairwise_p_distance, read_alignment, from_counts
from marker_columns import partial_hits, read_stockholm, supported_columns

sys.path.insert(0,str(Path(__file__).resolve().parent/'_build'))
from _marker_seed import Index, extract_regions, project_columns, pairwise_counts, search_alignments, split_contigs


def put(path, value):
    Path(path).write_text(json.dumps(value,indent=2,allow_nan=False)+'\n')


def fasta(path):
    name,parts=None,[]
    with Path(path).open() as stream:
        for line in stream:
            if line.startswith('>'):
                if name is not None: yield name,''.join(parts)
                name,parts=line[1:].split()[0],[]
            else: parts.append(line.strip())
    if name is not None: yield name,''.join(parts)


def read_hits(path,widths):
    hits=[]
    with Path(path).open() as stream:
        for line in stream:
            if not line.strip() or line.startswith('#'): continue
            f=line.split(maxsplit=15)
            if len(f)<15: raise ValueError('Malformed nhmmer row')
            contig,gene=f[0],f[2]
            hf,ht,af,at,ef,et,length=map(int,f[4:11])
            strand=f[11]
            start,end=min(af,at)-1,max(af,at)
            if gene not in widths or not 1<=hf<=ht<=widths[gene] or strand not in ('+','-'):
                raise ValueError('Invalid profile coordinates')
            if not 0<=start<end<=length or (strand=='+')!=(af<=at):
                raise ValueError('Invalid target coordinates')
            hits.append(dict(gene=gene,contig=contig,start=start,end=end,strand=strand,
                hmm_start=hf-1,hmm_end=ht,coverage=(ht-hf+1)/widths[gene],target_length=length,
                evalue=float(f[12]),score=float(f[13]),bias=float(f[14]),
                envelope_from=ef,envelope_to=et))
    return hits


def select_hits(hits):
    """Same complete-marker acceptance and copy/overlap rules as the baseline."""
    groups=defaultdict(list)
    for h in hits:
        if h['evalue']<=1e-7 and h['coverage']>=.70: groups[h['gene']].append(h)
    chosen={}
    for gene,rows in groups.items():
        loci=[]
        for h in sorted(rows,key=lambda h:(-h['score'],h['contig'],h['start'],h['strand'])):
            if not any(h['contig']==o['contig'] and h['strand']==o['strand'] and
                max(0,min(h['end'],o['end'])-max(h['start'],o['start']))>=
                .5*min(h['end']-h['start'],o['end']-o['start']) for o in loci): loci.append(h)
        if len(loci)==1: chosen[gene]=loci[0]
    conflicts=set()
    for a,ha in chosen.items():
        for b,hb in chosen.items():
            if a<b and ha['contig']==hb['contig'] and min(ha['end'],hb['end'])-max(ha['start'],hb['start'])>20:
                conflicts.update((a,b))
    return {g:h for g,h in chosen.items() if g not in conflicts}


def restore_hit(hit, window):
    """Map one independently verified window to original forward coordinates."""
    i,contig,a,b,length,size=window
    boundary=(a>0 and hit['start']<32) or (b<length and size-hit['end']<32)
    result=dict(hit,contig=contig,start=a+hit['start'],end=a+hit['end'],target_length=length,
        envelope_from=hit['envelope_from']+a,envelope_to=hit['envelope_to']+a)
    return i,result,boundary


def complete_missing(raw):
    complete=raw.copy()
    missing=np.argwhere(np.triu(~np.isfinite(raw),1))
    if not len(missing): return complete,0
    rows,cols=np.where(np.isfinite(raw)&~np.eye(len(raw),dtype=bool))
    # Explicit stored zero edges must remain zero edges, not absent edges.
    graph=csr_matrix((raw[rows,cols],(rows,cols)),shape=raw.shape)
    for i in np.unique(missing[:,0]):
        distances=dijkstra(graph,directed=False,indices=int(i))
        for _,j in missing[missing[:,0]==i]:
            if not np.isfinite(distances[j]): raise ValueError('Disconnected DNA evidence; no complete tree')
            complete[i,j]=complete[j,i]=distances[j]
    return complete,len(missing)


class MemoryBudget:
    """Admission control for estimated DP working sets, independent of evidence."""
    def __init__(self,gib):
        if not np.isfinite(gib) or gib <= 0:
            raise ValueError('Positive finite DP memory budget required')
        self.capacity=int(gib*2**30); self.free=self.capacity
        self.condition=threading.Condition()

    def run(self,jobs,estimate,work,threads):
        """work(job, seconds_until_start) for every job; results in job order.

        Jobs start in the given order, except that a job whose estimate does
        not fit in the free memory is passed over until it does: a worker
        waits only when no remaining job fits. Small jobs are deliberately
        held to the same budget: profile DP is bound by memory bandwidth, and
        letting them run beside the large working sets raised both the CPU
        time (+34%) and the wall time (+9%) of the 2882-genome first pass.
        """
        amounts=[min(self.capacity,max(1,int(estimate(job)))) for job in jobs]
        results=[None]*len(jobs); waiting=list(range(len(jobs))); failures=[]; begin=time.perf_counter()
        def worker():
            while True:
                with self.condition:
                    while True:
                        if failures or not waiting: return
                        at=next((k for k,j in enumerate(waiting) if amounts[j]<=self.free),None)
                        if at is not None: break
                        self.condition.wait()
                    j=waiting.pop(at); self.free-=amounts[j]
                try: results[j]=work(jobs[j],time.perf_counter()-begin)
                except BaseException as error: failures.append(error)
                finally:
                    with self.condition: self.free+=amounts[j]; self.condition.notify_all()
        workers=[threading.Thread(target=worker) for _ in range(min(threads,len(jobs)))]
        for w in workers: w.start()
        for w in workers: w.join()
        if failures: raise failures[0]
        return results


def search_cells(width,longest):
    """Largest DP matrix of one nhmmer process: profile width x the longest
    stretch it aligns, which HMMER bounds by a few profile lengths."""
    return width*min(4*width,longest)


def search_memory(width,longest):
    """Upper estimate of one nhmmer process; measured peaks stay below it
    (rpoB, 3728 columns: 0.38 GiB against 0.47)."""
    return 64*2**20+8*search_cells(width,longest)


def align_memory(width,longest):
    """Upper estimate of one hmmalign process (rpoB: 0.34 GiB against 0.4)."""
    return 64*2**20+24*width*longest


def search_work(width,bases,share=1):
    """Estimated nhmmer work, in profile columns x scanned bases.

    Every base passes the ungapped filter. A real locus is then aligned in
    full, which costs about as much as filtering 75 profile lengths; an
    assembly is expected to hold one locus of a marker, shared by `share`
    candidate regions.
    """
    return width*bases+75*width*width/share


def genome_work(width,bases,enrichment):
    """Estimated work of searching a whole assembly for one marker.

    `enrichment` is how many times more seeds the assembly shares with the
    marker's references than unrelated uniform DNA would: sequence of
    similar composition passes the ungapped filter far more often, and the
    search slows down with it.
    """
    return width*bases*(1+enrichment**3/50)


def split_work(items,cost,budget,floor):
    """Consecutive batches of about `budget` work each, in the given order.

    Every process touches its DP matrices once, whatever it then computes; a
    batch therefore carries at least `floor` work, so that this fixed cost
    (page faults, and resident memory across concurrent processes) stays a
    small part of it. A short remainder joins the batch before it.
    """
    target=max(budget,floor); batches=[]; chunk=[]; work=0
    for item in items:
        chunk.append(item); work+=cost(item)
        if work>=target: batches.append(chunk); chunk=[]; work=0
    if chunk:
        if batches and 2*work<target: batches[-1].extend(chunk)
        else: batches.append(chunk)
    return batches


def run(args):
    if args.codon_positions!='all' and (args.extra_loci or args.refine_rounds):
        raise ValueError('Codon-position ablation currently requires unchanged marker-only DNJ')
    started=time.perf_counter()
    out=args.output.resolve(); out.mkdir(parents=True,exist_ok=False)
    for name in ('windows','search','fallback','alignments'): (out/name).mkdir()
    with args.manifest.open() as stream: data=list(csv.DictReader(stream,delimiter='\t'))
    labels=[r['taxon'] for r in data]
    if len(labels)<3 or len(set(labels))!=len(labels): raise ValueError('At least three uniquely labelled inputs required')
    for r in data:
        stat=Path(r['path']).stat()
        if ('bytes' in r and stat.st_size!=int(r['bytes'])) or ('mtime_ns' in r and stat.st_mtime_ns!=int(r['mtime_ns'])):
            raise ValueError('Input manifest no longer matches FASTA')
    profiles=json.loads((args.library/'profiles.json').read_text())['profiles']
    genes=[r['gene'] for r in profiles]; widths={r['gene']:r['columns'] for r in profiles}
    partial_genes=set(genes if args.partial_markers is None else args.partial_markers)
    if partial_genes-set(genes): raise ValueError('Unknown partial marker')
    env=dict(os.environ,OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',LC_ALL='C')
    memory=MemoryBudget(args.dp_memory_gib)
    times={}; child_usage={}; children=[resource.getrusage(resource.RUSAGE_CHILDREN)]
    def stage(name,begin):
        times[name]=time.perf_counter()-begin
        # CPU and page faults of the external programs run by this stage.
        now=resource.getrusage(resource.RUSAGE_CHILDREN); before=children[0]; children[0]=now
        child_usage[name]=dict(user_seconds=now.ru_utime-before.ru_utime,system_seconds=now.ru_stime-before.ru_stime,
            minor_faults=now.ru_minflt-before.ru_minflt)
        put(out/'status.json',dict(stage=name,seconds=time.perf_counter()-started,timings=times))
        print(name,round(times[name],3),'s',flush=True)
    begin=time.perf_counter()
    refs=[]
    profile_context={}
    for gene in genes:
        refs.extend((gene,s) for name,s in fasta(args.library/'reference_dna'/(gene+'.fna')))
        profile_context[gene]=next(int(line.split()[1]) for line in (args.library/'profiles'/(gene+'.hmm')).read_text().splitlines() if line.startswith('MAXL'))
    index=Index(refs,args.seed.count('1'),64,3,128,args.seed); index.set_chance(args.seed_chance)
    if args.profile_context: index.set_padding(profile_context)
    index_stats=index.stats(); stage('index',begin)
    begin=time.perf_counter()
    paths=[r['path'] for r in data]
    windows={}; window_aliases={}; unique_window_count=0; job_cost={}; job_metrics={}
    found=[[] for _ in data]; fallback_needed=[]; jobs=[]; pairs=[]; scanned_bases=0; native_search=None
    reuse=args.alignment=='search'
    if args.search=='native':
        # Every candidate locus is aligned to the profile of its marker by
        # the scan itself, in the contig it lies in: no windows, no batches
        # and no other program. Markers without a significant hit are looked
        # for again with shorter seeds, twice; the last time only the best
        # seed chains of a marker are aligned.
        native_search=[]
        def tier(name,source,finder,needed,chunk=0):
            begin=time.perf_counter()
            if needed is None: tasks=[(i,[]) for i in range(len(paths))]
            else:
                # An input missing many markers is scanned as several tasks.
                tasks=[(i,wanted[k:k+(chunk or len(wanted))]) for i,wanted in enumerate(needed) if wanted for k in range(0,len(wanted),chunk or len(wanted))]
            finder.attach(str(args.library)); finder.set_band(args.band[0],args.band[1],3,not args.separate_regions,args.band_posterior)
            reports=[] if not tasks else finder.align([paths[i] for i,wanted in tasks],args.threads,[] if needed is None else [wanted for i,wanted in tasks])
            hits=0
            for (i,wanted),report in zip(tasks,reports):
                for gene,contig,start,end,reverse,first,last,evalue,score,bias,envelope_from,envelope_to,length,aligned,confident in report['hits']:
                    found[i].append(dict(gene=gene,contig=contig,start=start,end=end,strand='-' if reverse else '+',
                        hmm_start=first-1,hmm_end=last,coverage=(last-first+1)/widths[gene],target_length=length,
                        evalue=evalue,score=score,bias=bias,envelope_from=envelope_from,envelope_to=envelope_to,
                        source=source,aligned=(aligned,confident)))
                    hits+=1
            native_search.append(dict(stage=name,tasks=len(tasks),marker_pairs=len(genes)*len(paths) if needed is None else sum(len(w) for w in needed),
                hits=hits,loci=sum(r['loci'] for r in reports),band_cells=sum(r['cells'] for r in reports),
                anchors=sum(r['anchors'] for r in reports),widened=sum(r['widened'] for r in reports),
                flank_searches=sum(r['searched'] for r in reports),thread_seconds=sum(r['seconds'] for r in reports)))
            stage(name,begin)
            return reports
        def missing(): return [sorted(set(genes)-{h['gene'] for h in hs if h['evalue']<=1e-7}) for hs in found]
        scanned_bases=sum(r['bases'] for r in tier('native_profile_search','seed_window',index,None))
        if args.sensitive_seed:
            sensitive=Index(refs,args.sensitive_seed.count('1'),64,3,128,args.sensitive_seed); sensitive.set_chance(args.sensitive_seed_chance)
            tier('native_sensitive_search','sensitive_seed_window',sensitive,missing())
        if args.fallback_seed:
            last=Index(refs,args.fallback_seed.count('1'),64,3,128,args.fallback_seed); last.set_chance(args.fallback_seed_chance)
            last.set_budget(args.fallback_loci)
            needed=missing(); fallback_needed=[(i,set(wanted)) for i,wanted in enumerate(needed) if wanted]
            pairs=[(i,gene) for i,wanted in fallback_needed for gene in wanted]
            tier('native_fallback_search','full_search_fallback',last,needed,4)
    else:
        scan=index.collect(paths,args.threads); scanned=scan.reports()
        scan_summary=[(r['bases'],r['gene_anchors']) for r in scanned]
        scanned_bases=sum(r['bases'] for r in scanned)
        stage('scan',begin)
        begin=time.perf_counter()
        def window_jobs(scan,reports,prefix):
            """Search batches of one scan. The window DNA stays on the native
            side, which also writes the batch files; it is released afterwards."""
            nonlocal unique_window_count
            per_gene=defaultdict(list)
            # Reuse only identical DNA under the SAME profile. Preserve
            # every occurrence, coordinate and alternative-copy check.
            first=None if args.no_window_dedup else scan.first_identical(args.threads)
            named={}; ids={}; cost={}
            for i,report in enumerate(reports):
                candidates=Counter(w[0] for w in report['windows'])
                for j,w in enumerate(report['windows']):
                    gene,contig,a,b,length,size,uid=w
                    name=f'{prefix}W{i}_{j}'
                    windows[name]=(i,contig,a,b,length,size); named[uid]=name; ids[name]=uid
                    cost[name]=search_work(widths[gene],size,candidates[gene])
                    if first is None or first[uid]==uid:
                        window_aliases[name]=[name]
                        per_gene[gene].append(name); unique_window_count+=1
                    else: window_aliases[named[first[uid]]].append(name)
            # Balance estimated profile work, not the number of FASTA records:
            # two batches per thread, started largest first. Scanning one base
            # against one profile column costs about as much as first touching
            # one byte, so ten times the DP matrices is the least work per batch.
            total=sum(cost[n] for names in per_gene.values() for n in names)
            budget=max(1,total/(2*args.threads))
            jobs=[]; files=[]
            for gene,names in per_gene.items():
                floor=80*search_cells(widths[gene],max(windows[n][5] for n in names))
                batches=split_work(names,cost.__getitem__,budget,floor)
                if args.search_batch: batches=[b[k:k+args.search_batch] for b in batches for k in range(0,len(b),args.search_batch)]
                for batch,chunk in enumerate(batches):
                    tag=f'{prefix}{gene}_{batch}'
                    source=out/'windows'/(tag+'.fna')
                    files.append((str(source),[ids[name] for name in chunk],chunk))
                    estimate=search_memory(widths[gene],max(windows[n][5] for n in chunk))
                    jobs.append((tag,args.library/'profiles'/(gene+'.hmm'),source,estimate))
                    job_cost[tag]=sum(cost[n] for n in chunk)
            scan.write(files,args.threads); scan.release()
            jobs.sort(key=lambda job:-job_cost[job[0]])
            return jobs
        jobs=window_jobs(scan,scanned,'first_'); del scanned
        def search_job(job,waited):
            tag,hmm,source,estimate=job
            target=out/'search'/(tag+'.tbl')
            report=out/'search'/(tag+'.out')
            # The search aligns every hit it reports; printing those alignments costs it nothing more.
            command=[str(args.hmmer/'nhmmer'),'--cpu','0','--seed','42','--dna','--tformat','fasta','-Z','10','-E','1e-7','--incE','1e-7']
            command+=['--notextw','-o',str(report)] if reuse else ['--noali','-o',os.devnull]
            command+=['--tblout',str(target),str(hmm),str(source)]
            launched=time.perf_counter()
            with (out/'search'/(tag+'.log')).open('x') as log:
                subprocess.run(command,env=env,stdout=log,stderr=subprocess.STDOUT,check=True,timeout=600)
            job_metrics[tag]=dict(start_seconds=waited,execution_seconds=time.perf_counter()-launched)
            hits=read_hits(target,widths)
            if reuse:
                rows={(name,min(a,b)-1,max(a,b),'+' if a<=b else '-'):(first-1,last,aligned,confident)
                    for name,a,b,first,last,aligned,confident in search_alignments(str(report),hmm.stem)}
                for h in hits:
                    first,last,aligned,confident=rows[h['contig'],h['start'],h['end'],h['strand']]
                    if (first,last)!=(h['hmm_start'],h['hmm_end']): raise ValueError('Search report and hit table disagree')
                    h['aligned']=(aligned,confident)
                report.unlink()
            return tag,hits
        def search(jobs): return memory.run(jobs,lambda job:job[3],search_job,args.threads)
        boundary=[set() for _ in data]
        for tag,hits in search(jobs):
            for h in hits:
                for name in window_aliases[h['contig']]:
                    i,restored,edge=restore_hit(h,windows[name])
                    if edge: boundary[i].add(h['gene'])
                    found[i].append(dict(restored,source='seed_window'))
        stage('window_profile_search',begin)
        # Recover short/divergent loci using a more sensitive positional index,
        # ONLY for marker/sample combinations with no significant first-pass hit.
        # No sketch/tree/reference-score parameter is consulted.
        if args.sensitive_seed:
            begin=time.perf_counter()
            needed=[sorted(set(genes)-{h['gene'] for h in hs if h['evalue']<=1e-7}) for hs in found]
            sensitive=Index(refs,args.sensitive_seed.count('1'),64,3,128,args.sensitive_seed); sensitive.set_chance(args.sensitive_seed_chance)
            if args.profile_context: sensitive.set_padding(profile_context)
            extra=sensitive.collect(paths,args.threads,needed)
            jobs=window_jobs(extra,extra.reports(),'sensitive_')
            for tag,hits in search(jobs):
                for h in hits:
                    for name in window_aliases[h['contig']]:
                        i,restored,edge=restore_hit(h,windows[name])
                        if edge: boundary[i].add(h['gene'])
                        found[i].append(dict(restored,source='sensitive_seed_window'))
            stage('sensitive_window_search',begin)
        begin=time.perf_counter()
        fallback_needed=[]
        for i,hits in enumerate(found):
            missing=set(genes)-{h['gene'] for h in hits if h['evalue']<=1e-7 and (h['coverage']>=.70 or not args.partial_fallback)}
            # A cropped target can change HMMER's domain decomposition. Re-run
            # competing/fragmented hits in original contig context; do NOT join
            # their coordinate spans into manufactured full-marker coverage.
            fragmented=set()
            if args.fragment_fallback:
                for gene in genes:
                    loci=[]
                    for h in sorted((h for h in hits if h['gene']==gene),key=lambda h:-h['score']):
                        if not any(h['contig']==o['contig'] and h['strand']==o['strand'] and
                            max(0,min(h['end'],o['end'])-max(h['start'],o['start']))>=
                            .5*min(h['end']-h['start'],o['end']-o['start']) for o in loci): loci.append(h)
                    if len(loci)>1: fragmented.add(gene)
            needed=missing|boundary[i]|fragmented
            if needed: fallback_needed.append((i,needed))
        # Every (assembly, marker) pair is an independent search of WHOLE original
        # contigs with identical settings, run as its own process and the slowest
        # expected first. Contigs are searched independently of one another, so a
        # pair expected to outlast the others is searched as several files of
        # whole contigs at once.
        chance_rate=2/4**args.seed.count('1')  # a seed matches unrelated uniform DNA on either strand
        def pair_work(i,gene):
            bases,shared=scan_summary[i]
            return genome_work(widths[gene],bases,shared.get(gene,0)/(chance_rate*bases*index_stats['reference_bases'][gene]))
        pairs=[(i,gene) for i,needed in fallback_needed for gene in genes if gene in needed]
        work={pair:pair_work(*pair) for pair in pairs}
        fallback_budget=max(1,sum(work.values())/(4*args.threads))
        pieces={}
        for (i,gene),amount in work.items():
            wanted=min(args.threads,math.ceil(amount/fallback_budget))
            if wanted>1: pieces[i]=max(pieces.get(i,1),wanted)
        files=[[str(out/'fallback'/f'{i}_{part}.fna') for part in range(count)] for i,count in pieces.items()]
        written=split_contigs([(paths[i],names) for i,names in zip(pieces,files)],args.threads)
        parts={i:[(name,size) for name,size in zip(names,sizes) if size] for i,names,sizes in zip(pieces,files,written)}
        jobs=[]; job_pair=[]; job_work=[]
        for (i,gene),amount in work.items():
            targets=parts[i] if amount>fallback_budget and len(parts.get(i,()))>1 else [(paths[i],scan_summary[i][0])]
            for part,(target,size) in enumerate(targets):
                jobs.append((f'fallback_{i}_{part}_{gene}',args.library/'profiles'/(gene+'.hmm'),Path(target),search_memory(widths[gene],size)))
                job_pair.append((i,gene)); job_work.append(amount*size/scan_summary[i][0])
        order=sorted(range(len(jobs)),key=lambda k:-job_work[k])
        by_pair=defaultdict(list)
        for k,(tag,hits) in zip(order,search([jobs[k] for k in order])): by_pair[job_pair[k]].append((k,hits))
        for i,needed in fallback_needed:
            found[i]=[h for h in found[i] if h['gene'] not in needed]
            for gene in genes:
                for k,hits in sorted(by_pair.get((i,gene),()),key=lambda item:item[0]):
                    found[i].extend(dict(h,source='full_search_fallback') for h in hits)
        stage('fallback_search',begin)
    def realign(calls,sequences,all_msa):
        """Aligns the extracted DNA of every call to its profile anew."""
        begin=time.perf_counter()
        records={g:{} for g in genes}
        for i,(selected,seqs) in enumerate(zip(calls,sequences)):
            for hit,seq in zip(selected,seqs): records[hit['gene']][labels[i]]=(seq,hit)
        align_jobs=[]; duplicate_maps={}
        alignment_work=sum(widths[g]*sum(len(s) for s in {seq for seq,h in items.values()}) for g,items in records.items())
        align_budget=max(1,alignment_work/(2*args.threads))
        for gene,items in records.items():
            unique={}; aliases={}
            for label,(sequence,hit) in items.items():
                if sequence not in unique: unique[sequence]=label
                aliases[label]=unique[sequence]
            duplicate_maps[gene]=aliases
            pairs=[(label,seq) for seq,label in unique.items()]
            # hmmalign fills its matrices (24 bytes per cell) about as fast as it
            # first touches them: sixteen sequences per process keep that small.
            floor=16*widths[gene]*max((len(seq) for label,seq in pairs),default=0)
            batches=split_work(pairs,lambda pair:widths[gene]*len(pair[1]),align_budget,floor)
            if args.align_batch: batches=[b[k:k+args.align_batch] for b in batches for k in range(0,len(b),args.align_batch)]
            for batch,selected in enumerate(batches):
                tag=f'{gene}_{batch}'
                path=out/'alignments'/(tag+'.fna')
                with path.open('x') as stream:
                    for label,seq in selected: stream.write('>'+label+'\n'+seq+'\n')
                estimate=align_memory(widths[gene],max(len(seq) for label,seq in selected))
                align_jobs.append((gene,tag,path,estimate))
        def align_job(job,waited):
            gene,tag,source,estimate=job; stock=out/'alignments'/(tag+'.sto')
            with stock.open('x') as stream,(out/'alignments'/(tag+'.log')).open('x') as log:
                subprocess.run([str(args.hmmer/'hmmalign'),'--dna','--outformat','Stockholm',
                    str(args.library/'profiles'/(gene+'.hmm')),str(source)],env=env,stdout=stream,stderr=log,check=True,timeout=600)
            aligned,posterior,rf=read_stockholm(stock)
            expected=dict(fasta(source))
            if set(aligned)!=set(expected): raise ValueError('Profile alignment lost or added samples')
            return gene,aligned,posterior,rf
        evidence={g:{} for g in genes}
        alignment_prepared=time.perf_counter()
        # Largest working sets first, so that the few wide profiles do not queue
        # behind one another at the end.
        for gene,aligned,posterior,rf in memory.run(sorted(align_jobs,key=lambda job:-job[3]),lambda job:job[3],align_job,args.threads):
            for label in aligned: evidence[gene][label]=(aligned[label],posterior[label],rf)
        alignment_executed=time.perf_counter()
        full_calls=partial_calls=0
        for gene in genes:
            for label,(sequence,hit) in records[gene].items():
                aligned,posterior,rf=evidence[gene][duplicate_maps[gene][label]]
                # Native loop validates every original residue and fixed profile
                # column; it changes neither filtering nor gap/strand semantics.
                value=project_columns(aligned,posterior,rf,sequence,widths[gene],
                    hit['hmm_start'],hit['hmm_end'],not hit['full'] or args.uniform_posterior)
                if hit['full']: full_calls+=1
                else: partial_calls+=1
                if len(value)!=widths[gene]: raise ValueError('Profile width mismatch')
                all_msa[gene][label]=value
        return full_calls,partial_calls,dict(source='hmmalign',prepare_seconds=alignment_prepared-begin,
            execution_and_parse_seconds=alignment_executed-alignment_prepared,
            column_projection_seconds=time.perf_counter()-alignment_executed)
    begin=time.perf_counter()
    calls=[]; requested=[]
    for i,hits in enumerate(found):
        accepted=select_hits(hits)
        partial,skipped=partial_hits(hits,accepted,partial_genes)
        selected=[dict(h,full=True) for h in accepted.values()]+[dict(h,full=False) for h in partial.values()]
        selected.sort(key=lambda h:genes.index(h['gene']))
        calls.append(selected)
        requested.append([(h['contig'],h['start'],h['end'],h['target_length'],h['strand']=='-') for h in selected])
    all_msa={g:{} for g in genes}; full_calls=partial_calls=0
    if reuse:
        # Every call is a hit the search has already aligned to its profile:
        # those columns are the alignment. Nothing is extracted or realigned.
        for label,selected in zip(labels,calls):
            for hit in selected:
                aligned,confident=hit['aligned']
                row=confident if not hit['full'] or args.uniform_posterior else aligned
                all_msa[hit['gene']][label]='-'*hit['hmm_start']+row+'-'*(widths[hit['gene']]-hit['hmm_end'])
                if hit['full']: full_calls+=1
                else: partial_calls+=1
        alignment_detail=dict(source='search')
    else:
        sequences=extract_regions([r['path'] for r in data],requested,args.threads)
        stage('extraction',begin)
        begin=time.perf_counter()
        full_calls,partial_calls,alignment_detail=realign(calls,sequences,all_msa); del sequences
    for found_hits in found+calls:
        for h in found_hits: h.pop('aligned',None)
    concatenated=[''.join(all_msa[g].get(label,'-'*widths[g]) for g in genes) for label in labels]
    if any(not any(c in 'ACGT' for c in s) for s in concatenated): raise ValueError('Zero-evidence sample; refuse to drop leaves')
    with (out/'markers.fna').open('x') as stream:
        for label,seq in zip(labels,concatenated): stream.write('>'+label+'\n'+seq+'\n')
    stage('alignment',begin)
    coding_sites=None
    if args.codon_positions!='all':
        begin=time.perf_counter()
        from marker_phase import library_phases,select_codon_columns
        phase,phase_markers=library_phases(args.library)
        concatenated,phase_mask=select_codon_columns(concatenated,phase,args.codon_positions)
        with (out/'selected_markers.fna').open('x') as stream:
            for label,seq in zip(labels,concatenated): stream.write('>'+label+'\n'+seq+'\n')
        np.save(out/'phase_mask.npy',phase_mask,allow_pickle=False)
        coding_sites=dict(positions=[1,2],retain_unmapped=args.codon_positions=='not3',
            rule=('Unanimous CDS phase among at least 2 complete reference CDSs; '+
                  ('unknown-phase columns retain original quality mask' if args.codon_positions=='not3' else 'conflicts excluded')),
            full_columns=len(phase),mappable_columns=int((phase>0).sum()),selected_columns=int(phase_mask.sum()),
            phase_vector_sha256=hashlib.sha256(phase.tobytes()).hexdigest(),
            selected_alignment_sha256=hashlib.sha256((out/'selected_markers.fna').read_bytes()).hexdigest(),
            markers=[{k:v for k,v in item.items() if k not in ('votes','original_msa_columns_0based')} for item in phase_markers])
        put(out/'phase_summary.json',coding_sites)
        stage('codon_column_projection',begin)
    raw=completed=None
    if not args.markers_only:
        begin=time.perf_counter()
        m,n=pairwise_counts(concatenated,args.threads)
        raw=from_counts(m,n)
        matrix,completed=complete_missing(raw)
        matrix_path=out/('marker_distances.phy' if args.extra_loci else 'distances.phy')
        with matrix_path.open('x') as stream:
            stream.write(str(len(labels))+'\n')
            for label,row in zip(labels,matrix): stream.write(label+'\t'+'\t'.join(format(x,'.17g') for x in row)+'\n')
        stage('distance',begin)
        begin=time.perf_counter()
        tree=out/('marker_tree.nwk' if args.extra_loci else ('dnj.nwk' if args.refine_rounds else 'tree.nwk'))
        with (out/'dnj.log').open('x') as log:
            subprocess.run([str(args.dnj),'tree','-m','dnj','-t',str(args.threads),'-i',str(matrix_path),'-o',str(tree)],
                stdout=log,stderr=subprocess.STDOUT,check=True,timeout=600)
        # No reference tree is read; exact leaf completeness is an output invariant.
        import dendropy
        parsed=dendropy.Tree.get(path=str(tree),schema='newick',preserve_underscores=True)
        output_labels=[leaf.taxon.label for leaf in parsed.leaf_node_iter()]
        if len(output_labels)!=len(labels) or set(output_labels)!=set(labels): raise ValueError('Incomplete output tree')
        stage('dnj_and_output_check',begin)
    extension=None
    if args.extra_loci:
        begin=time.perf_counter()
        from locus_extension import extend
        extra,extension=extend(labels,[r['path'] for r in data],calls,tree,matrix,out/'extra_loci',args.threads,args.extra_loci)
        concatenated=[a+b for a,b in zip(concatenated,extra)]
        with (out/'extended.fna').open('x') as stream:
            for label,seq in zip(labels,concatenated): stream.write('>'+label+'\n'+seq+'\n')
        stage('extra_locus_discovery_alignment',begin)
        begin=time.perf_counter()
        np.save(out/'marker_raw_observed.npy',raw)
        m,n=pairwise_counts(concatenated,args.threads)
        raw=from_counts(m,n);matrix,completed=complete_missing(raw)
        matrix_path=out/'distances.phy'
        with matrix_path.open('x') as stream:
            stream.write(str(len(labels))+'\n')
            for label,row in zip(labels,matrix): stream.write(label+'\t'+'\t'.join(format(x,'.17g') for x in row)+'\n')
        tree=out/('dnj.nwk' if args.refine_rounds else 'tree.nwk')
        with (out/'extended_dnj.log').open('x') as log:
            subprocess.run([str(args.dnj),'tree','-m','dnj','-t',str(args.threads),'-i',str(matrix_path),'-o',str(tree)],
                stdout=log,stderr=subprocess.STDOUT,check=True,timeout=600)
        parsed=dendropy.Tree.get(path=str(tree),schema='newick',preserve_underscores=True)
        if sorted(leaf.taxon.label for leaf in parsed.leaf_node_iter())!=sorted(labels):
            raise ValueError('Extended tree changed the complete leaf set')
        stage('extra_locus_distance_dnj_output',begin)
    refinement=None
    if args.refine_rounds:
        begin=time.perf_counter()
        from marker_refine import refine_tree
        refinement=refine_tree(labels,concatenated,tree,out/'tree.nwk',args.threads,args.refine_rounds,args.refine_candidates,args.refine_categorical)
        stage('site_likelihood_refinement',begin)
    total=time.perf_counter()-started
    metrics=dict(state='complete',fasta_to_tree_seconds=total,timings=times,child_process_usage=child_usage,taxa=len(labels),
        input_bytes=sum(Path(r['path']).stat().st_size for r in data),threads=args.threads,
        profile_library=str(args.library),index=index_stats,seed_windows=len(windows),
        searched_unique_windows=unique_window_count,window_dedup=not args.no_window_dedup,
        window_bases=sum(w[5] for w in windows.values()),scanned_bases=scanned_bases,
        fallback_assemblies=len(fallback_needed),fallback_jobs=len(jobs),fallback_marker_pairs=len(pairs),
        accepted_complete_markers=full_calls,partial_markers=partial_calls,missing_pairs_completed=completed,
        partial_gene_policy=sorted(partial_genes),columns=len(concatenated[0]),
        codon_positions=args.codon_positions,coding_sites=coding_sites,
        uniform_posterior=args.uniform_posterior,profile_context=args.profile_context,
        fragment_fallback=args.fragment_fallback,partial_fallback=args.partial_fallback,
        seeds=dict(first=args.seed,first_chance=args.seed_chance,second=args.sensitive_seed,second_chance=args.sensitive_seed_chance),
        search=args.search,native_search=native_search,
        alignment_source=args.alignment,alignment_detail=alignment_detail,
        refinement=refinement,
        extension=extension,
        inference_uses_reference_tree=False,reads_cached_test_evidence=False,
        alignment_sha256=hashlib.sha256((out/'markers.fna').read_bytes()).hexdigest(),
        note='Fixed reference DNA/profile library is reusable; its loading/indexing IS timed. Compilation and input-cache eviction are not timed. Timing includes fresh search, extraction, alignment, distance, tree and leaf validation. Extra audit exports follow timer.')
    put(out/'metrics.json',metrics)
    # The alignment and its metrics are final: a caller may go on while the
    # audit records below are written.
    (out/'markers.ready.tmp').write_text('complete\n'); (out/'markers.ready.tmp').replace(out/'markers.ready')
    put(out/'calls.json',dict(zip(labels,calls)))
    # Recorded in an order that does not depend on how searches were batched.
    rank={gene:k for k,gene in enumerate(genes)}
    put(out/'hits.json',{label:sorted(hits,key=lambda h:(rank[h['gene']],h['contig'],h['start'],h['end'],h['strand'],h['source'],-h['score']))
        for label,hits in zip(labels,found)})
    put(out/'job_metrics.json',job_metrics)
    put(out/'windows.json',{name:dict(sample=labels[w[0]],contig=w[1],start=w[2],end=w[3],length=w[4]) for name,w in windows.items()})
    if raw is not None: np.save(out/'raw_observed.npy',raw)
    put(out/'status.json',dict(state='complete',fasta_to_tree_seconds=total))
    print(json.dumps(metrics),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--manifest',type=Path,required=True)
    p.add_argument('--library',type=Path,default=Path(__file__).resolve().parent/'markers'/'bac31',
                   help='Bacterial DNA marker library (default: bundled bac31)')
    p.add_argument('--hmmer',type=Path,help='HMMER bin directory; needed by --search nhmmer and --alignment hmmalign')
    p.add_argument('--search',choices=('nhmmer','native'),default='nhmmer',help='Profile search: nhmmer on seed windows and whole assemblies, '
        'or the banded alignment of every seed locus within this program')
    p.add_argument('--band',type=int,nargs=2,default=(24,2),metavar=('WIDTH','SPREAD'),help='Native search: profile columns aligned on either side of a seed, '
        'and bases from the nearest seed per further column')
    p.add_argument('--band-posterior',type=float,default=1e-4,help='Native search: a locus with one profile region is aligned within the cells '
        'its alignments pass through with at least this probability; 0 aligns it in the whole band')
    p.add_argument('--separate-regions',action='store_true',help='Native search diagnostic: every profile region of a locus is its own envelope')
    p.add_argument('--fallback-seed',default='11011011011',help='Native search: seed of the last pass over markers still missing; empty disables it')
    p.add_argument('--fallback-seed-chance',type=float,default=1e-3)
    p.add_argument('--fallback-loci',type=int,default=8,help='Native search: most seed chains of a marker aligned per assembly in the last pass')
    p.add_argument('--dnj',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True)
    p.add_argument('--threads',type=int,default=128)
    p.add_argument('--seed',default='11011011011011011',help='Bases read by a seed (1) within its span; '
        'the default follows the first two positions of six codons. It must read the same from both ends')
    p.add_argument('--seed-chance',type=float,default=1e-9,help='Seed chains expected by chance, per assembly base and '
        'reference strand, that a candidate region may still be explained by; 0 accepts every chain of three')
    p.add_argument('--sensitive-seed',default='11011011011011',help='Seed of the second pass over markers still missing; empty disables it')
    p.add_argument('--sensitive-seed-chance',type=float,default=1e-7)
    p.add_argument('--alignment',choices=('hmmalign','search'),default='hmmalign',help='Where the profile alignment of a marker call comes from: '
        'hmmalign extracts the call and aligns it anew; search keeps the alignment the profile search made of that hit')
    p.add_argument('--dp-memory-gib',type=float,default=16,help='Estimated concurrent profile-DP working-set budget; measured RSS is reported separately')
    p.add_argument('--profile-context',action='store_true',help='Retain each DNA profile MAXL of real context on both sides of seed windows')
    p.add_argument('--partial-fallback',action='store_true',help='Search whole assemblies also for markers verified only in part; expensive conservative diagnostic')
    p.add_argument('--fragment-fallback',action='store_true',help='Rescan original contigs for nonredundant multiple hits; expensive conservative diagnostic')
    p.add_argument('--uniform-posterior',action='store_true',help='Use the same PP 9/* column acceptance for complete and partial markers')
    p.add_argument('--no-window-dedup',action='store_true',help='Diagnostic: search identical profile/window DNA separately')
    p.add_argument('--refine-rounds',type=int,default=0,help='Experimental F81 site-likelihood NNI rounds; disabled by default')
    p.add_argument('--refine-candidates',type=int,default=64,help='Maximum internal edges given five-branch fitting per round')
    p.add_argument('--refine-categorical',action='store_true',help='Experimental four fixed site-rate classes, fitted on the initial DNA tree')
    p.add_argument('--extra-loci',type=int,default=0,help='Experimental paired-flank loci outside called markers; 0 disables, first prototype budget 256')
    p.add_argument('--codon-positions',choices=('all','12','not3'),default='all',help='Experimental column mask: 12 keeps reliable phase 1+2; not3 also retains unknown-phase columns; all keeps existing behavior')
    p.add_argument('--search-batch',type=int,default=0,help='Most windows per nhmmer process; 0 leaves it to the work estimate')
    p.add_argument('--align-batch',type=int,default=0,help='Most sequences per hmmalign process; 0 leaves it to the work estimate')
    p.add_argument('--markers-only',action='store_true',help='Stop after the marker alignment: no DNA distance matrix or tree (callers that build their own tree)')
    p.add_argument('--partial-markers',nargs='*',help='Default: all markers; supply an explicit list to reproduce a previous ablation')
    args=p.parse_args()
    if args.hmmer is None and (args.search=='nhmmer' or args.alignment=='hmmalign'): p.error('--hmmer is required by --search nhmmer and --alignment hmmalign')
    if args.threads<1 or min(args.search_batch,args.align_batch)<0: p.error('Positive thread count and non-negative batch sizes required')
    if not np.isfinite(args.dp_memory_gib) or args.dp_memory_gib<=0: p.error('Positive finite DP memory budget required')
    if args.refine_rounds<0 or args.refine_candidates<1: p.error('Invalid refinement budget')
    if args.extra_loci<0: p.error('Invalid extra-locus budget')
    if args.markers_only and (args.extra_loci or args.refine_rounds): p.error('--markers-only builds no tree to extend or refine')
    run(args)
