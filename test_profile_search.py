"""The native profile search: fixed nhmmer 3.4 results, and the banded scan against the full matrix."""
from pathlib import Path
import random
import sys
import tempfile
import unittest

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE/'_build'))
from _marker_seed import Index, Profile

LIBRARY=HERE/'markers'/'bac31'
SEED='11011011011011011'

def rc(s): return s.translate(str.maketrans('ACGT','TGCA'))[::-1]

def fasta(path):
    records=[]
    for line in Path(path).read_text().splitlines():
        if line.startswith('>'): records.append([line[1:].split()[0],''])
        else: records[-1][1]+=line.strip()
    return [(name,dna.upper()) for name,dna in records]

def references(genes): return [(gene,dna) for gene in genes for _,dna in fasta(LIBRARY/'reference_dna'/(gene+'.fna'))]

def locus(gene,which,seed):
    """A reference with every 21st base changed, between 400 random bases on either side."""
    rng=random.Random(seed); other={'A':'C','C':'G','G':'T','T':'A'}
    dna=fasta(LIBRARY/'reference_dna'/(gene+'.fna'))[which][1]
    changed=''.join(other[c] if i%21==20 else c for i,c in enumerate(dna))
    return ''.join(rng.choices('ACGT',k=400))+changed+''.join(rng.choices('ACGT',k=400))

# What `nhmmer --notextw -Z 10` (HMMER 3.4) reports for locus(gene, which,
# seed). The pipeline searches with -Z 10 and the native E-value uses the
# same 2e7 residues, counting both strands. Fields: first and last node,
# first and last base (from 1), bit score, bias, E-value, then the
# profile-column strings (one character per node; an insertion has no
# column and a deletion is '-'), and the same strings with a posterior
# below 0.9 replaced by '-'.
NHMMER={
    ('rpmA',5,11):(1,251,401,651,169.6,10.9,2.5e-49,
        'ATGGCAAGTAAAGCGAGCGGAGGTTCAACACGGAACGGTAGCGATAGTATTTCAAAAAGATTCGGTGTAAAGAGGTACGACGGACAGTTCGTAAAGGCTGGAAAGATTATAGTCAGACAAAGGGGCACGAGAATTTATCCGGGTAACAACGTAGGAATGGGCTCAGAGTACACTTTATTTGCACTCAACGACGGTTATGTTTACTTTGACACGAGGAGGAAGAAGAAGTTGGTAAGCGTCCTTTCTCCGGA',
        '-TGGCAAGTAAAGCGAGCGGAGGTTCAACACGGAACGGTAGCGATAGTATTTCAAAAAGATTCGGTGTAAAGAGGTACGACGGACAGTTCGTAAAGGCTGGAAAGATTATAGTCAGACAAAGGGGCACGAGAATTTATCCGGGTAACAACGTAGGAATGGGCTCAGAGTACACTTTATTTGCACTCAACGACGGTTATGTTTACTTTGACACGAGGAGGAAGAAGAAGTTGGTAAGCGTCC----------'),
    ('rpsS',9,12):(1,278,401,687,182.0,6.3,4.1e-53,
        'ATGTCTAGGTCGGTGAAGAACGGTCCCTTCGTTGATAAAAATCTGTATAAGCGAGTTGTCGATATGAACAAACATAGAAATAAAAAGGTGATCAATTCGTATTCGCGTTGTTCCACGATTATCCCTGAAATGGTGGGGTTCACTATCTCGGTGCACAAAGGCAAGTCGTGGATCCCAGTTTACATTACGGAGGAGTTTGTTGGGCATAAGCTGGGTGAATTATCTCCGACTCGTGTGTTCCGAGGGCATAGCGGTTCTGACAATAAAGTGGGAAGGTA',
        '-TGTCTAGGTCGGTGAAGAACGGTCCCTTCGTTGATAAAAATCTGTATAAGCGAGTTGTCGATATGAACAA-----GAAATAAAAAGGTGATCAATTCGTATTCGCGTTGTTCCACGATTATCCCTGAAATGGTGGGGTTCACTATCTCGGTGCACAAAGGCAAGTCGTGGATCCCAGTTTACATTACGGAGGAGTTTGTTGGGCATAAGCTGGGTGAATTATCTCCGACTCGTGTGTTCCGAGGGCATAGCGGTTCTGACAATAAAG----------'),
}

def searcher(genes,pattern=SEED,chance=1e-9):
    index=Index(references(genes),pattern.count('1'),64,3,128,pattern)
    index.set_chance(chance); index.attach(str(LIBRARY))
    return index

def plain(reports): return [[h[:13]+(h[13],h[14]) for h in r['hits']] for r in reports]

class ProfileSearchTest(unittest.TestCase):
    def setUp(self):
        self.temp=tempfile.TemporaryDirectory(); self.dir=Path(self.temp.name)

    def tearDown(self): self.temp.cleanup()

    def write(self,name,contigs):
        path=self.dir/name; path.write_text(''.join(f'>{n}\n{dna}\n' for n,dna in contigs))
        return str(path)

    def test_profile_header(self):
        for gene in ('rpmA','rpoB'):
            text=(LIBRARY/'profiles'/(gene+'.hmm')).read_text().splitlines()
            header={line.split()[0]:line.split()[1] for line in text[:12]}
            profile=Profile(str(LIBRARY/'profiles'/(gene+'.hmm')))
            self.assertEqual((profile.width,profile.longest),(int(header['LENG']),int(header['MAXL'])))

    def test_full_matrix_reproduces_nhmmer(self):
        for (gene,which,seed),(first,last,base_from,base_to,score,bias,evalue,aligned,confident) in NHMMER.items():
            dna=locus(gene,which,seed); profile=Profile(str(LIBRARY/'profiles'/(gene+'.hmm')))
            for reverse in (False,True):
                sequence=rc(dna) if reverse else dna
                # The full matrix also occupies a few columns by chance; only a
                # significant region is a hit.
                found=[]
                for region_from,region_to in profile.regions(sequence,reverse):
                    hit=profile.rescore(sequence,reverse,region_from,region_to,True)
                    if hit is not None and hit['evalue']<=1e-7: found.append(hit)
                self.assertEqual(len(found),1)
                hit=found[0]
                self.assertEqual((hit['hmm_from'],hit['hmm_to'],hit['from'],hit['to']),(first,last,base_from-1,base_to))
                self.assertAlmostEqual(hit['score'],score,delta=.06); self.assertAlmostEqual(hit['bias'],bias,delta=.06)
                self.assertAlmostEqual(hit['evalue']/evalue,1,delta=.06)
                self.assertEqual(hit['aligned'],aligned)
                self.assertEqual(hit['confident'],confident)

    def test_scan_reproduces_nhmmer_on_both_strands(self):
        index=searcher(['rpmA','rpsS','rpsK'])
        for (gene,which,seed),(first,last,base_from,base_to,score,bias,evalue,aligned,confident) in NHMMER.items():
            dna=locus(gene,which,seed)
            # 400 bases of flank: a contig barely longer than the marker. The
            # chain used to reject it, because every shifted copy of the
            # match was counted as its own seed.
            path=self.write('both.fna',[('fwd',dna),('rev',rc(dna))])
            hits=index.align([path],1)[0]['hits']
            self.assertEqual([(h[0],h[1],h[4]) for h in hits],[(gene,'fwd',False),(gene,'rev',True)])
            for h in hits:
                span=(base_from-1,base_to) if not h[4] else (len(dna)-base_to,len(dna)-base_from+1)
                self.assertEqual((h[2],h[3],h[5],h[6],h[12]),span+(first,last,len(dna)))
                self.assertAlmostEqual(h[8],score,delta=.06); self.assertAlmostEqual(h[9],bias,delta=.06)
                self.assertAlmostEqual(h[7]/evalue,1,delta=.06)
                self.assertEqual(h[13],aligned)
                self.assertEqual(h[14],confident)

    def test_random_dna_has_no_hit(self):
        rng=random.Random(3)
        path=self.write('none.fna',[('c',''.join(rng.choices('ACGT',k=300000)))])
        report=searcher(['rpmA','rpsS'])
        self.assertEqual(report.align([path],1)[0]['hits'],[])

    def genomes(self):
        """Inputs with several markers each, on either strand, some contigs longer than a piece of the scan."""
        rng=random.Random(41); paths=[]; placed=[]
        picks=[('rpmA',1),('rpsS',2),('rpsK',3),('rplS',4),('rpmA',7),('rpsK',11),('rplS',0),('rpsS',14)]
        for i in range(5):
            contigs=[]; here=[]
            for c in range(1+i%3):
                parts=[]; at=0
                for _ in range(2+rng.randrange(3)):
                    gap=''.join(rng.choices('ACGT',k=rng.randrange(200,200000 if (i+c)%2 else 4000)))
                    gene,which=rng.choice(picks); dna=locus(gene,which,rng.randrange(1000))[400:-400]
                    if rng.random()<.5: dna=rc(dna)
                    parts+=[gap,dna]; at+=len(gap); here.append((gene,f'c{i}_{c}',at,at+len(dna))); at+=len(dna)
                parts.append(''.join(rng.choices('ACGT',k=rng.randrange(1,500))))
                contigs.append((f'c{i}_{c}',''.join(parts)))
            paths.append(self.write(f'g{i}.fna',contigs)); placed.append(here)
        return paths,placed

    def test_threads_order_and_requested_markers(self):
        genes=['rpmA','rpsS','rpsK','rplS']
        index=searcher(genes); paths,placed=self.genomes()
        separately=plain([index.align([path],1)[0] for path in paths])
        for found,here in zip(separately,placed):
            # Every placed marker is found within its place, and nothing else.
            self.assertEqual(sorted((h[0],h[1]) for h in found),sorted((gene,contig) for gene,contig,a,b in here))
            for h in found:
                # Ends move by a few dozen bases with the band; the hit still
                # covers the planted gene and sits on it.
                self.assertTrue(any(gene==h[0] and contig==h[1] and abs(h[2]-a)<=64 and abs(h[3]-b)<=64
                    and min(h[3],b)-max(h[2],a)>=0.8*(b-a) for gene,contig,a,b in here))
        for threads in (1,4):
            self.assertEqual(plain(index.align(paths,threads)),separately)
            self.assertEqual(plain(index.align(paths[::-1],threads)),separately[::-1])
        wanted=[['rpsK','rpmA'] if i%2 else ['rplS'] for i in range(len(paths))]
        self.assertEqual(plain(index.align(paths,2,wanted)),[[h for h in found if h[0] in some] for found,some in zip(separately,wanted)])
        self.assertEqual(plain(index.align(paths,1,[[] for _ in paths])),[[] for _ in paths])

    def test_long_contig_is_scanned_in_pieces(self):
        # A long contig is scanned in overlapping pieces. The locus is planted
        # on the joins. The band and the local composition move an end by a
        # column relative to the same gene with a short flank; the piece
        # boundary must not drop it or move it further.
        dna=locus('rpsS',9,12)[400:-400]; index=searcher(['rpsS']); rng=random.Random(8)
        alone=index.align([self.write('alone.fna',[('c','ACGT'*50+dna+'ACGT'*50)])],1)[0]['hits'][0]
        for at in ((1<<18)-140,(1<<18)-len(dna),(1<<18)+3,(1<<19)-10,3*(1<<18)-len(dna)//2):
            left=''.join(rng.choices('ACGT',k=at)); right=''.join(rng.choices('ACGT',k=(1<<18)+777))
            for reverse in (False,True):
                contig=left+(rc(dna) if reverse else dna)+right
                hits=index.align([self.write('long.fna',[('c',contig)])],1)[0]['hits']
                self.assertEqual(len(hits),1)
                h=hits[0]
                self.assertEqual(h[4],reverse)
                self.assertLessEqual(h[2],at+16); self.assertGreaterEqual(h[3],at+len(dna)-16)
                self.assertLessEqual(abs(h[5]-alone[5]),8); self.assertLessEqual(abs(h[6]-alone[6]),8)
                self.assertAlmostEqual(h[8],alone[8],delta=1)

    def test_budget_keeps_the_best_chains(self):
        # Three copies of a marker, the second one whole, the others halves.
        dna=locus('rpsK',3,5)[400:-400]; rng=random.Random(2)
        gap=lambda: ''.join(rng.choices('ACGT',k=3000))
        contigs=[('a',gap()+dna[:len(dna)//2]+gap()),('b',gap()+dna+gap()),('c',gap()+rc(dna[len(dna)//3:])+gap())]
        path=self.write('copies.fna',contigs)
        every=plain(searcher(['rpsK','rpmA']).align([path],1))[0]
        self.assertEqual([h[1] for h in every],['a','b','c'])
        for budget,expected in ((1,['b']),(2,['b','c']),(3,['a','b','c']),(8,['a','b','c'])):
            index=searcher(['rpsK','rpmA']); index.set_budget(budget)
            for threads in (1,2):
                found=plain(index.align([path,path],threads))
                self.assertEqual(found[0],found[1])
                self.assertEqual([h[1] for h in found[0]],expected)
                self.assertEqual(found[0],[h for h in every if h[1] in expected])

    def test_interrupted_marker(self):
        # 300 foreign bases shift the diagonal out of the seed band, so each
        # half is its own chain. At 1e-6 both halves are reported, and they
        # do not share profile nodes.
        dna=locus('rpsS',9,12)[400:-400]; rng=random.Random(6); half=len(dna)//2
        contig='ACGT'*100+dna[:half]+''.join(rng.choices('ACGT',k=300))+dna[half:]+'ACGT'*100
        index=searcher(['rpsS']); index.set_chance(1e-6)
        hits=index.align([self.write('split.fna',[('c',contig)])],1)[0]['hits']
        self.assertEqual(len(hits),2)
        self.assertLessEqual(hits[0][3],400+half+8); self.assertGreaterEqual(hits[1][2],400+half+300-8)
        self.assertLess(hits[0][6],hits[1][5]+8)
        self.assertLessEqual(hits[0][5],2); self.assertGreaterEqual(hits[1][6],270)

    def test_many_large_bands_in_one_thread(self):
        # A thread returns the cells of a large band and goes on with small ones.
        index=searcher(['rpoB','rpmA']); rng=random.Random(12)
        big=fasta(LIBRARY/'reference_dna'/'rpoB.fna')[0][1]; small=locus('rpmA',5,11)
        # The first third of the marker is cut out and set 900 bases ahead:
        # the search for the missing profile end has to reach for it.
        third=len(big)//3
        moved=big[:third]+''.join(rng.choices('ACGT',k=900))+big[third:]
        path=self.write('big.fna',[('big',small+moved+small),('small',small)])
        first=plain(index.align([path],1))
        self.assertEqual({h[0] for h in first[0]},{'rpoB','rpmA'})
        self.assertEqual(sum(h[0]=='rpmA' for h in first[0]),3)
        self.assertEqual(plain(index.align([path,path,path],1)),first*3)
        self.assertEqual(plain(index.align([path,path,path],3)),first*3)

if __name__=='__main__': unittest.main()
