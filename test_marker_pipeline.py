import copy
from pathlib import Path
import tempfile
import threading
import time
import unittest
import numpy as np

from marker_pipeline import complete_missing, read_hits, select_hits, restore_hit, MemoryBudget, split_work, search_work, genome_work


def hit(gene='a',start=100,end=400,score=100,strand='+',coverage=1):
    return dict(gene=gene,contig='c',start=start,end=end,score=score,strand=strand,
        coverage=coverage,evalue=1e-20)


class PipelineTest(unittest.TestCase):
    def test_restoration_does_not_mutate_shared_hit(self):
        h=dict(hit(),envelope_from=90,envelope_to=410,target_length=500)
        before=dict(h)
        i,a,edge=restore_hit(h,(3,'c3',1000,1500,5000,500))
        j,b,_=restore_hit(h,(4,'c4',2000,2500,6000,500))
        self.assertEqual((i,j,a['start'],b['start']),(3,4,1100,2100))
        self.assertEqual(h,before)
        self.assertFalse(edge)
        self.assertEqual((a['envelope_from'],b['target_length']),(1090,6000))

    def test_memory_budget_invalid(self):
        for x in (0,-1,float('nan'),float('inf')):
            with self.assertRaises(ValueError): MemoryBudget(x)

    def test_memory_budget_runs_every_job_within_capacity(self):
        budget=MemoryBudget(8/2**30); lock=threading.Lock(); used=[0,0]; running=[0,0]; started=[]
        def work(job,waited):
            with lock:
                used[0]+=min(8,job); used[1]=max(used[1],used[0])
                running[0]+=1; running[1]=max(running[1],running[0]); started.append(job)
            time.sleep(.02)
            with lock: used[0]-=min(8,job); running[0]-=1
            return job*10
        jobs=[5,6,2,1,9,3,3,1]
        self.assertEqual(budget.run(jobs,lambda job:job,work,4),[job*10 for job in jobs])
        self.assertLessEqual(used[1],8)
        self.assertLessEqual(running[1],4)
        self.assertEqual(sorted(started),sorted(jobs))
        self.assertEqual(budget.free,budget.capacity)
        # 6 does not fit beside 5; the smaller jobs behind it start instead.
        self.assertLess(started.index(2),started.index(6))
        self.assertLess(started.index(1),started.index(6))
        self.assertEqual(budget.run([],lambda job:job,work,4),[])

    def test_memory_budget_reports_failure_and_recovers(self):
        budget=MemoryBudget(1)
        def work(job,waited):
            if job==3: raise RuntimeError('failed')
            return job
        with self.assertRaises(RuntimeError): budget.run(list(range(8)),lambda job:1,work,3)
        self.assertEqual(budget.free,budget.capacity)
        self.assertEqual(budget.run([1,2],lambda job:1,work,3),[1,2])

    def test_work_batches_keep_order_and_minimum(self):
        cost=lambda x:x
        self.assertEqual(split_work([5,5,5,5,1],cost,10,0),[[5,5],[5,5,1]])
        self.assertEqual(split_work([5,5,5,5,1],cost,10,12),[[5,5,5],[5,1]])
        self.assertEqual(split_work([1,1,1],cost,10,0),[[1,1,1]])
        self.assertEqual(split_work([20,1,20],cost,10,0),[[20],[1,20]])
        self.assertEqual(split_work([],cost,10,0),[])
        items=list(range(1,40))
        for budget in (1,7,50,10**6):
            self.assertEqual([x for batch in split_work(items,cost,budget,3) for x in batch],items)

    def test_work_estimates(self):
        # One expected locus is shared by the candidate regions of an assembly.
        self.assertEqual(search_work(100,1000,1)-search_work(100,1000,4),.75*75*100*100)
        self.assertGreater(genome_work(100,1000,8),5*genome_work(100,1000,1))
        self.assertEqual(genome_work(100,1000,0),100*1000)

    def test_duplicate_window_is_not_duplicate_copy(self):
        self.assertEqual(set(select_hits([hit(),hit(start=101,end=399,score=99)])),{'a'})
        self.assertEqual(select_hits([hit(),hit(start=500,end=800)]),{})

    def test_opposite_strands_are_distinct_loci(self):
        self.assertEqual(select_hits([hit(),hit(strand='-')]),{})

    def test_profile_and_overlap_gates_unchanged(self):
        self.assertEqual(select_hits([hit(coverage=.69)]),{})
        self.assertEqual(select_hits([hit(),hit(gene='b',start=350,end=650)]),{})
        self.assertEqual(set(select_hits([hit(),hit(gene='b',start=390,end=650)])),{'a','b'})

    def test_missing_completion_keeps_observed_and_zero_edges(self):
        raw=np.array([[0,0,np.nan],[0,0,.2],[np.nan,.2,0.]])
        result,count=complete_missing(raw)
        self.assertEqual(count,1)
        self.assertEqual(result[0,2],.2)
        np.testing.assert_array_equal(result[np.isfinite(raw)],raw[np.isfinite(raw)])
        with self.assertRaises(ValueError): complete_missing(np.array([[0,np.nan],[np.nan,0.]]))

    def test_hit_coordinates_both_strands(self):
        with tempfile.TemporaryDirectory() as d:
            path=Path(d)/'hits.tbl'
            path.write_text('c - gene - 2 99 51 150 40 160 500 + 1e-20 80 0 x\n'
                'c - gene - 2 99 450 351 460 340 500 - 1e-20 80 0 x\n')
            a,b=read_hits(path,{'gene':100})
            self.assertEqual((a['start'],a['end'],b['start'],b['end']),(50,150,350,450))
            self.assertEqual(a['coverage'],.98)


if __name__=='__main__': unittest.main()
