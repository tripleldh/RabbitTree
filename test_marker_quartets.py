from itertools import combinations
import unittest

import dendropy
import numpy as np

from marker_quartets import encode_gene, fit_lengths, informative_sites, marker_groups, select_topology
from _marker_refine import marker_quartet_scores
from tree_regions import _Rooted


def tree(newick):
    return dendropy.Tree.get(data=newick, schema='newick', rooting='force-unrooted')


class MarkerQuartetTest(unittest.TestCase):
    def test_missing_sites_and_redundancy(self):
        seqs = ['xAACGx','xAACGx','xAA-Nx','xAGR?x','xAGGCx','xAGTCx','xTCGCx','xTCGGx']
        groups = marker_groups(seqs,1,5)
        self.assertEqual(groups['AACG'],[0,1])
        self.assertEqual(set(groups),{'AACG','AGGC','AGTC','TCGC','TCGG'})
        self.assertEqual(informative_sites(list(groups)),3)
        self.assertEqual(informative_sites(['A','C','G','T']),0)

    def test_native_votes_match_direct_weighted_quartets(self):
        gene = tree('((u:0.5,v:0.3):0.12,w:0.4,(x:0.1,y:0.2,z:0.3):0.09);')
        groups = dict(u=[0,1],v=[2],w=[3],x=[4],y=[5],z=[6])
        expanded = tree('(((A:0,B:0):0.5,C:0.3):0.12,D:0.4,(E:0.1,F:0.2,G:0.3):0.09);')
        metric = expanded.phylogenetic_distance_matrix()
        tips = [expanded.taxon_namespace.require_taxon(label=x) for x in 'ABCDEFG']
        dist = np.array([[metric(a,b) for b in tips] for a in tips])
        # H has no observations for this locus.
        colors = np.random.default_rng(42).integers(0,3,size=(40,8),dtype=np.uint8)
        for information in (0,1,17):
            encoded = encode_gene(gene,groups,8,information)
            weights = encoded[3]
            actual = marker_quartet_scores(*encoded,colors,2)
            expected = np.zeros(len(colors))
            for ids in combinations(range(7),4):
                a,b,c,d = ids
                pairs = [(a,b,c,d),(a,c,b,d),(a,d,b,c)]
                sums = [dist[i,j]+dist[k,l] for i,j,k,l in pairs]
                best, middle, _ = np.argsort(sums)
                span = (sums[middle]-sums[best])/2
                i,j,k,l = pairs[best]
                four_colors = colors[:,ids]
                three_sides = (four_colors.min(axis=1)==0) & (four_colors.max(axis=1)==2) & (four_colors==1).any(axis=1)
                agreement = three_sides & ((colors[:,i]==colors[:,j]) | (colors[:,k]==colors[:,l]))
                expected[agreement] += np.prod(weights[list(ids)]) * -np.expm1(-information*span)
            np.testing.assert_allclose(actual,expected,atol=1e-12)

    def test_zero_signal_keeps_b_and_additive_lengths_are_recovered(self):
        labels = list('ABCDE')
        b = tree('((A:0.2,B:0.1):0.1,C:0.4,(D:0.3,E:0.1):0.2);')
        f = tree('((A,C),B,(D,E));')
        mixed,_ = select_topology(b,f,labels,[(0,None)],1)
        self.assertEqual(_Rooted(mixed,labels).splits,_Rooted(b,labels).splits)
        def distances(t):
            tips=[t.taxon_namespace.require_taxon(label=x) for x in labels]
            metric=t.phylogenetic_distance_matrix()
            return np.array([[metric(a,b) for b in tips] for a in tips])
        original=distances(b)
        self.assertEqual(fit_lengths(mixed,labels,original),0)
        np.testing.assert_allclose(distances(mixed),original,atol=1e-12)

    def test_marker_evidence_selects_a_mixture_of_input_splits(self):
        labels = list('ABCDEFGH')
        first = tree('(((A,B),C),D,((E,F),(G,H)));')
        fast = tree('(((A,C),B),D,((E,G),(F,H)));')
        marker = tree('(((A,B),C),D,((E,G),(F,H)));')
        for node in marker.preorder_node_iter():
            if node.parent_node is not None:
                node.edge_length = .2
        encoded = encode_gene(marker, {name:[i] for i,name in enumerate(labels)}, len(labels), 12)
        selected, report = select_topology(first,fast,labels,[(12,encoded)],2)
        self.assertEqual(_Rooted(selected,labels).splits,_Rooted(marker,labels).splits)
        self.assertGreater(report['B_only_selected'],0)
        self.assertGreater(report['fast_only_selected'],0)

    def test_native_rejects_disconnected_nodes(self):
        with self.assertRaises(ValueError):
            marker_quartet_scores([0,1,-1],[0,0,0,1],[1],[1.,1.],[1.,1.,1.],
                                  np.zeros((1,2),np.uint8),1)


if __name__ == '__main__':
    unittest.main()
