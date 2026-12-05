import unittest

import dendropy
import numpy as np

from marker_panel import balanced_screen, common_columns, four_side_probes, select_families


class PanelTests(unittest.TestCase):
    def test_group_numbering_invariant(self):
        labels=list('abcdefgh');groups=[0,0,1,1,2,3,4,5]
        a=balanced_screen(labels,groups,labels,6)
        b=balanced_screen(labels,[99-g for g in groups],labels,6)
        self.assertEqual(a,b)
        self.assertEqual(len({groups[labels.index(x)] for x in a}),6)
        self.assertNotIn('a',balanced_screen(labels,groups,labels[1:],6))

    def test_four_sides_root_order_invariant(self):
        labels=list('abcdefgh')
        a=dendropy.Tree.get(data='(((a,b),(c,d)),((e,f),(g,h)));',schema='newick')
        b=dendropy.Tree.get(data='((h,g),(f,e),((d,c),(b,a)));',schema='newick')
        pa,ma=four_side_probes(a,labels)
        pb,mb=four_side_probes(b,labels)
        np.testing.assert_array_equal(pa,pb);self.assertEqual(ma,mb)
        self.assertEqual(pa.shape,(16,4))
        self.assertTrue(all(len(set(q))==4 for q in pa))

    def test_same_columns_not_gene_presence(self):
        rows=['AA--AC','AA--AC','--AAAC','--AAAC']
        np.testing.assert_array_equal(common_columns(rows,[[0,1,2,3]]),[2])
        changed=[s.replace('A','G').replace('C','T') for s in rows]
        np.testing.assert_array_equal(common_columns(rows,[[0,1,2,3]]),common_columns(changed,[[0,1,2,3]]))
        with self.assertRaises(ValueError):common_columns(rows,[[0,1,1,3]])

    def test_complementarity_and_no_forced_budget(self):
        chosen,report=select_families([1000,1],{'high':[200,0],'low':[0,100],'poor':[1,1]},maximum=8)
        self.assertEqual(chosen,['low','high'])
        self.assertNotIn('poor',report['eligible'])
        chosen,_=select_families([1000,1],{'high':[200,0],'low':[0,100]},incompatible=[('low','high')])
        self.assertEqual(chosen,['low'])


if __name__=='__main__':unittest.main()
