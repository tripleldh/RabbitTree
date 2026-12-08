"""Sequence-only coordinate/strand/fallback-contract tests; no biological scores."""
import gzip
from pathlib import Path
import random
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parent/'_build'))
from _marker_seed import Index, extract_regions, search_alignments, split_contigs

def rc(s):
    return s.translate(str.maketrans('ACGT','TGCA'))[::-1]

class SeedTest(unittest.TestCase):
    def setUp(self):
        self.temp=tempfile.TemporaryDirectory()
        self.path=Path(self.temp.name)/'input.fna'
        rng=random.Random(712)
        self.ref=''.join(rng.choices('ACGT',k=450))
        self.index=Index([('a',self.ref)],8,32,3,32)

    def tearDown(self): self.temp.cleanup()

    def test_both_strands_and_original_coordinates(self):
        sequence='N'*300+self.ref+'N'*500+rc(self.ref)+'N'*300
        self.path.write_text('>ctg\n'+sequence+'\n')
        a=self.index.scan([str(self.path)],1)[0]
        b=self.index.scan([str(self.path)],2)[0]
        self.assertEqual(a['windows'],b['windows'])
        self.assertEqual(len(a['windows']),2)
        for w in a['windows']:
            self.assertEqual(w[5],sequence[w[2]:w[3]])
            self.assertEqual(w[4],len(sequence))

    def test_indel_and_ambiguous_breaks(self):
        sequence='N'*100+self.ref[:220]+'NNNNNNNNNNN'+self.ref[220:]+'N'*100
        self.path.write_text('>ctg\n'+sequence+'\n')
        w=self.index.scan([str(self.path)],1)[0]['windows']
        self.assertEqual(len(w),1)
        self.assertLessEqual(w[0][2],100)
        self.assertGreaterEqual(w[0][3],561)

    def test_duplicate_references_do_not_multiply_support(self):
        index=Index([('a',self.ref),('a',self.ref)],8,32,3,32)
        self.assertEqual(index.stats()['reference_sequences'],1)

    def test_no_hit_does_not_manufacture_locus(self):
        self.path.write_text('>ctg\n'+'N'*1000+'\n')
        self.assertEqual(self.index.scan([str(self.path)],1)[0]['windows'],[])

    def test_second_pass_only_searches_requested_genes(self):
        index=Index([('a',self.ref),('b',self.ref)],8,32,3,32)
        self.path.write_text('>c\n'+self.ref+'\n')
        result=index.scan([str(self.path)],2,[['b']])
        self.assertEqual({w[0] for w in result[0]['windows']},{'b'})
        self.assertEqual(index.scan([str(self.path)],1,[[]])[0]['windows'],[])

    def test_palindromic_seeds_preserve_both_orientations(self):
        ref=list(self.ref);masked=['N']*len(ref)
        for pos,half in ((30,'AAGC'),(120,'CTAG'),(230,'GACA')):
            seed=half+rc(half);ref[pos:pos+8]=seed;masked[pos:pos+8]=seed
        index=Index([('a',''.join(ref))],8,32,3,32)
        self.path.write_text('>c\n'+'N'*300+rc(''.join(masked))+'N'*300+'\n')
        windows=index.scan([str(self.path)],1)[0]['windows']
        self.assertEqual(len(windows),1)
        self.assertLessEqual(windows[0][2],300)
        self.assertGreaterEqual(windows[0][3],750)

    def test_gzip_extraction_and_range_check(self):
        path=self.path.with_suffix('.gz')
        with gzip.open(path,'wt') as stream: stream.write('>ctg\n'+self.ref+'\n')
        result=extract_regions([str(path)],[[('ctg',5,50,450,False),('ctg',5,50,450,True)]],2)
        self.assertEqual(result,[[self.ref[5:50],rc(self.ref[5:50])]])
        with self.assertRaises(RuntimeError): extract_regions([str(path)],[[('ctg',5,500,450,False)]],1)

    def test_collected_windows_match_scan(self):
        other=Path(self.temp.name)/'other.fna'; third=Path(self.temp.name)/'third.fna'
        self.path.write_text('>ctg\n'+'N'*300+self.ref+'N'*500+rc(self.ref)+'N'*300+'\n')
        other.write_text('>x\n'+'N'*300+self.ref+'N'*300+'\n>y\n'+'N'*40+self.ref+'N'*40+'\n')
        third.write_text('>z\n'+'N'*300+self.ref+'N'*300+'\n')
        index=Index([('a',self.ref),('b',self.ref)],8,32,3,32)
        paths=[str(self.path),str(other),str(third)]
        plain=index.scan(paths,2); scan=index.collect(paths,2); reports=scan.reports()
        flat=[w for r in plain for w in r['windows']]
        self.assertEqual([w[:5]+(len(w[5]),) for w in flat],[w[:6] for r in reports for w in r['windows']])
        self.assertEqual([w[6] for r in reports for w in r['windows']],list(range(len(flat))))
        self.assertEqual([r['bases'] for r in plain],[r['bases'] for r in reports])
        # A window repeats an earlier one only with the same marker AND DNA.
        expected=[]; seen={}
        for uid,w in enumerate(flat): expected.append(seen.setdefault((w[0],w[5]),uid))
        self.assertLess(len(set(expected)),len(expected))
        for threads in (1,3): self.assertEqual(scan.first_identical(threads),expected)
        half=len(flat)//2; names=[f'W{uid}' for uid in range(len(flat))]
        files=[(str(Path(self.temp.name)/'a.fna'),list(range(half)),names[:half]),
               (str(Path(self.temp.name)/'b.fna'),list(range(half,len(flat)))[::-1],names[half:][::-1]),
               (str(Path(self.temp.name)/'empty.fna'),[],[])]
        scan.write(files,2)
        for path,ids,chosen in files:
            self.assertEqual(Path(path).read_text(),''.join('>'+n+'\n'+flat[uid][5]+'\n' for uid,n in zip(ids,chosen)))
        with self.assertRaises(RuntimeError): scan.write(files[:1],1)
        with self.assertRaises(ValueError): scan.write([(str(Path(self.temp.name)/'c.fna'),[0],[])],1)
        with self.assertRaises(IndexError): scan.write([(str(Path(self.temp.name)/'c.fna'),[len(flat)],['w'])],1)
        self.assertFalse((Path(self.temp.name)/'c.fna').exists())
        scan.release()
        with self.assertRaises(IndexError): scan.write([(str(Path(self.temp.name)/'c.fna'),[0],['w'])],1)

    def test_spaced_seed_reads_through_every_third_base(self):
        # Every third base differs, as at synonymous codon positions.
        other={'A':'C','C':'G','G':'T','T':'A'}
        changed=''.join(other[c] if i%3==2 else c for i,c in enumerate(self.ref))
        sequence='N'*300+changed+'N'*500+rc(changed)+'N'*300
        self.path.write_text('>ctg\n'+sequence+'\n')
        self.assertEqual(self.index.scan([str(self.path)],1)[0]['windows'],[])
        spaced=Index([('a',self.ref)],8,32,3,32,'11011011011')
        self.assertEqual((spaced.stats()['k'],spaced.stats()['span']),(8,11))
        windows=spaced.scan([str(self.path)],1)[0]['windows']
        self.assertEqual(len(windows),2)
        self.assertLessEqual(windows[0][2],300); self.assertGreaterEqual(windows[0][3],750)
        self.assertLessEqual(windows[1][2],1250); self.assertGreaterEqual(windows[1][3],1700)
        # The same pattern written as consecutive bases is the plain index.
        self.path.write_text('>ctg\n'+'N'*300+self.ref+'N'*300+'\n')
        self.assertEqual(Index([('a',self.ref)],8,32,3,32,'1'*8).scan([str(self.path)],1)[0]['windows'],
                         self.index.scan([str(self.path)],1)[0]['windows'])

    def test_seed_pattern_validation(self):
        for k,pattern in ((8,'110110110110'),(8,'1101101101'),(9,'11011011011'),(8,'1x011011011'),(8,'0110110110110110')):
            with self.assertRaises(ValueError): Index([('a',self.ref)],k,32,3,32,pattern)

    def test_chain_must_exceed_chance(self):
        # Exactly three collinear seeds of the reference in a long contig.
        parts=['N'*1000]
        for at in (40,140,240): parts+=[self.ref[at:at+8],'N'*92]
        self.path.write_text('>ctg\n'+''.join(parts)+'N'*100000+'\n')
        scan=self.index.collect([str(self.path)],1); report=scan.reports()[0]
        self.assertEqual((report['anchors'],report['gene_anchors']),(3,{'a':3}))
        self.assertEqual(len(report['windows']),1)
        self.assertEqual(self.index.stats()['reference_bases'],{'a':450})
        # Three scattered matches on 100 kb fall into one diagonal band by
        # chance about twice in a million contigs.
        for chance,expected in ((1e-9,1),(1e-12,0)):
            index=Index([('a',self.ref)],8,32,3,32); index.set_chance(chance)
            self.assertEqual(len(index.scan([str(self.path)],1)[0]['windows']),expected)
            self.assertEqual(index.stats()['chance_chains_per_base'],chance)
        # A real locus carries far more seeds than any chance level asks for.
        self.path.write_text('>ctg\n'+'N'*300+self.ref+'N'*100000+'\n')
        index=Index([('a',self.ref)],8,32,3,32); index.set_chance(1e-30)
        self.assertEqual(len(index.scan([str(self.path)],1)[0]['windows']),1)
        for chance in (-1,float('nan'),float('inf')):
            with self.assertRaises(ValueError): index.set_chance(chance)

    def test_split_contigs_keeps_whole_contigs_balanced(self):
        rng=random.Random(5); lengths=[100,400,250,50,300]
        contigs=[(f'c{i}',''.join(rng.choices('ACGTn',k=n))) for i,n in enumerate(lengths)]
        path=self.path.with_suffix('.gz')
        with gzip.open(path,'wt') as stream:
            for name,seq in contigs: stream.write(f'>{name} description\n'+'\n'.join(seq[i:i+70] for i in range(0,len(seq),70))+'\n')
        outputs=[str(Path(self.temp.name)/f'part{i}.fna') for i in range(3)]
        self.assertEqual(split_contigs([(str(path),outputs)],2),[[400,350,350]])
        def read(p):
            records=[]
            for line in Path(p).read_text().splitlines():
                if line.startswith('>'): records.append([line[1:],''])
                else: records[-1][1]+=line
            return [tuple(r) for r in records]
        self.assertEqual([read(p) for p in outputs],[[contigs[1]],[contigs[3],contigs[4]],[contigs[0],contigs[2]]])
        with self.assertRaises(RuntimeError): split_contigs([(str(path),outputs)],1)
        # More files than contigs: the surplus is not created.
        more=[str(Path(self.temp.name)/f'more{i}.fna') for i in range(7)]
        sizes=split_contigs([(str(path),more)],1)[0]
        self.assertEqual(sorted(sizes),[0,0,50,100,250,300,400])
        self.assertEqual([Path(p).exists() for p in more],[bool(n) for n in sizes])
        with self.assertRaises(ValueError): split_contigs([(str(path),[])],1)
        with self.assertRaises(RuntimeError): split_contigs([(str(Path(self.temp.name)/'absent.fna'),[str(Path(self.temp.name)/'x.fna')])],1)

    def test_one_thread_serves_many_inputs(self):
        # A thread keeps its reader and working memory from input to input;
        # nothing of an earlier (longer, richer or failed) input may show.
        rng=random.Random(99)
        refs=[('g%d'%g,''.join(rng.choices('ACGT',k=300+40*g))) for g in range(5)]
        index=Index(refs,8,32,3,32)
        paths=[]; sources=[]
        for i in range(14):
            contigs={}
            for c in range(1+(i*3)%5):
                parts=[]
                for _ in range(rng.randrange(0,4)):
                    gene=rng.choice(refs)[1]
                    parts+=[''.join(rng.choices('ACGT',k=rng.randrange(50,3000 if i%4 else 60000))),gene if rng.random()<.5 else rc(gene)]
                parts.append(''.join(rng.choices('ACGT',k=rng.randrange(1,400))))
                contigs[f'c{i}_{c} note']=''.join(parts)
            width=(60,80,7,100000)[i%4]
            text=''.join('>'+name+'\n'+'\n'.join(dna[at:at+width] for at in range(0,len(dna),width))+'\n' for name,dna in contigs.items())
            path=Path(self.temp.name)/(f'in{i}.fna.gz' if i%5==2 else f'in{i}.fna')
            if i%5==2:
                with gzip.open(path,'wt') as stream: stream.write(text)
            else: path.write_text(text)
            paths.append(str(path)); sources.append({name.split()[0]:dna for name,dna in contigs.items()})
        def plain(reports): return [{k:v for k,v in r.items() if k!='seconds'} for r in reports]
        separately=plain([index.scan([path],1)[0] for path in paths])
        self.assertGreater(sum(len(r['windows']) for r in separately),20)
        for threads in (1,4):
            self.assertEqual(plain(index.scan(paths,threads)),separately)
            self.assertEqual(plain(index.scan(paths[::-1],threads)),separately[::-1])
        for report,source in zip(separately,sources):
            self.assertEqual(report['bases'],sum(len(dna) for dna in source.values()))
            for gene,contig,start,end,length,dna in report['windows']:
                self.assertEqual(dna,source[contig][start:end]); self.assertEqual(length,len(source[contig]))
        collected=index.collect(paths,1)
        self.assertEqual([[w[:5]+(len(w[5]),) for w in r['windows']] for r in separately],
                         [[w[:6] for w in r['windows']] for r in collected.reports()])
        self.assertEqual([r['gene_anchors'] for r in collected.reports()],[r['gene_anchors'] for r in separately])
        selected=[['g1','g3'] if i%2 else [] for i in range(len(paths))]
        self.assertEqual(plain(index.scan(paths,1,selected)),plain([index.scan([path],1,[genes])[0] for path,genes in zip(paths,selected)]))
        bad=Path(self.temp.name)/'bad.fna'; bad.write_text('>same\n'+refs[0][1]+'\n>same\n'+refs[1][1]+'\n')
        with self.assertRaises(RuntimeError): index.scan(paths[:7]+[str(bad)]+paths[7:],1)
        self.assertEqual(plain(index.scan([str(bad.with_name('in0.fna'))]+paths[1:],1)),separately)
        regions=[[(contig,start,end,length,bool(n%2)) for n,(gene,contig,start,end,length,dna) in enumerate(r['windows'])] for r in separately]
        expected=[[dna if not n%2 else rc(dna) for n,(gene,contig,start,end,length,dna) in enumerate(r['windows'])] for r in separately]
        for threads in (1,3): self.assertEqual(extract_regions(paths,regions,threads),expected)

    def test_anchor_arrays_grow_within_a_contig(self):
        # More anchors than the arrays of a thread start with (2^21): every
        # position of a homopolymer run meets every seed of the reference run.
        rng=random.Random(5)
        ref=''.join(rng.choices('CG',k=200))+'A'*300+''.join(rng.choices('CG',k=200))
        index=Index([('a',ref)],8,0,3,32)
        run='A'*10000; flank=''.join(rng.choices('ACGT',k=500))
        big=Path(self.temp.name)/'big.fna'; big.write_text('>run\n'+flank+run+flank+'\n')
        small=Path(self.temp.name)/'small.fna'; small.write_text('>s\n'+'N'*50+ref+'N'*50+'\n')
        def plain(reports): return [{k:v for k,v in r.items() if k!='seconds'} for r in reports]
        alone=plain(index.scan([str(big)],1)); usual=plain(index.scan([str(small)],1))
        self.assertGreaterEqual(alone[0]['anchors'],(len(run)-7)*(300-7))
        self.assertGreater(alone[0]['anchors'],1<<21)
        self.assertEqual(alone[0]['gene_anchors'],{'a':alone[0]['anchors']})
        for w in alone[0]['windows']: self.assertEqual(w[5],(flank+run+flank)[w[2]:w[3]])
        for threads in (1,2):
            self.assertEqual(plain(index.scan([str(small),str(big),str(small),str(big)],threads)),usual+alone+usual+alone)

    def report(self,hits,model='gene',finished=True):
        """A search report as nhmmer prints it without a line width: (target, first column, profile line, target line, codes, first base, last base)."""
        text=['# nhmmer :: search a DNA model against a DNA database','Query:       gene  [M=40]','Scores for complete hits:','',
              'Annotation for each hit  (and alignments):']
        for target,first,profile,bases,codes,start,end in hits:
            last=first+sum(c!='.' for c in profile)-1
            pad=' '*(len(target)-len(model)) if len(target)>len(model) else ''
            text+=[f'>> {target}  some description','    score  bias    Evalue   hmmfrom    hmm to     alifrom    ali to      envfrom    env to       sq len      acc',
                   '   ------ ----- ---------   -------   -------    --------- ---------    --------- ---------    ---------    ----',
                   f' !  100.0   1.0   1e-30  {first:8d}  {last:8d} ..  {start:8d}  {end:8d} ..  {start:8d}  {end:8d} ..      9000    0.90','',
                   '  Alignment:','  score: 100.0 bits',
                   f'  {"":>12s} {"":>5s} {"x"*len(profile)} RF',
                   f'  {model:>12s} {first:5d} {profile} {last}',
                   f'  {"":>12s} {"":>5s} {" "*len(profile)}',
                   f'  {target:>12s} {start:5d} {bases} {end}',
                   f'  {"":>12s} {"":>5s} {codes} PP','']
        if finished: text+=['Internal pipeline statistics summary:','//','[ok]']
        path=Path(self.temp.name)/'search.out'; path.write_text('\n'.join(text)+'\n')
        return str(path)

    def test_search_alignments_follow_profile_columns(self):
        hits=[('ctg1',3,'acg.tacgt','ACGaT-CNT','99*98.9*5',11,18),   # an insertion, a deletion, an ambiguous base, low confidence
              ('ctg2',10,'acgt','tgca','****',40,37),                   # reverse strand, bases in lower case
              ('gene',1,'ac','AC','98',5,6)]                            # a target named like the profile
        found=search_alignments(self.report(hits),'gene')
        self.assertEqual(found,[('ctg1',11,18,3,10,'ACGT-CNT','ACG--C--'),('ctg2',40,37,10,13,'TGCA','TGCA'),('gene',5,6,1,2,'AC','A-')])
        self.assertEqual(search_alignments(self.report([]),'gene'),[])

    def test_search_alignments_reject_damaged_reports(self):
        good=('ctg1',3,'acg.tacgt','ACGaT-CNT','99*89.9*5',11,18)
        with self.assertRaisesRegex(RuntimeError,'Incomplete'): search_alignments(self.report([good],finished=False),'gene')
        with self.assertRaisesRegex(RuntimeError,'Malformed'): search_alignments(self.report([good]),'other')
        with self.assertRaisesRegex(RuntimeError,'Malformed'): search_alignments(self.report([good[:4]+('99*89.9*',)+good[5:]]),'gene')
        with self.assertRaisesRegex(RuntimeError,'span'): search_alignments(self.report([good[:5]+(11,19)]),'gene')
        with self.assertRaisesRegex(RuntimeError,'Cannot open'): search_alignments(str(Path(self.temp.name)/'absent.out'),'gene')

    def test_duplicate_contig_rejected(self):
        self.path.write_text('>ctg\n'+self.ref+'\n>ctg\n'+self.ref+'\n')
        with self.assertRaises(RuntimeError): self.index.scan([str(self.path)],1)
        with self.assertRaises(RuntimeError): self.index.collect([str(self.path)],1)

if __name__=='__main__': unittest.main()
