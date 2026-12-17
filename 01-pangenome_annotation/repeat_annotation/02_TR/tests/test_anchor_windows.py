import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'scripts'))
from anchor_union_region import node_regions, select_call
from legacy import vntr_fun, vnre_fun_moti


class AnchorTests(unittest.TestCase):
    def test_external_nodes_cannot_locate_a_tr(self):
        from anchor_union_region import SharedIndex
        for gap in [0, 1, 499, 500, 501]:
            rows = [('L',90,100,'x',10,20,True), ('R',120,130,'x',20+gap,30+gap,True)]
            self.assertEqual(list(SharedIndex(rows).overlapping(100,120)), [])
            self.assertEqual(node_regions(rows,100,120), [])

    def test_internal_boundary_clipping(self):
        from anchor_union_region import SharedIndex
        rows = [('N',0,100,'x',50,150,True)]
        result, = node_regions(SharedIndex(rows).overlapping(99,120),99,120,details=True)
        self.assertEqual(result[1:3], (149,150))
        self.assertEqual(result[-1], ('internal','N','N','.','.'))

    def test_internal_node_does_not_require_nearby_flanks(self):
        rows = [('L',0,10,'x',0,10,True), ('I',610,620,'x',210,220,True),
                ('R',1300,1320,'x',1000,1020,True)]
        windows = node_regions(rows,600,630,details=True)
        self.assertTrue(windows)
        self.assertTrue(all(w[-1][0] == 'internal' for w in windows))
        self.assertTrue(all(w[5:7] == (210,220) for w in windows))

    def test_one_base_overlap_is_sufficient(self):
        for module in (vntr_fun,vnre_fun_moti):
            runs = [[(9,11),(12,14)]]
            self.assertEqual(module.cal_cn1(runs,3,0.3,(4,10))[0],2)
            self.assertIsNone(module.cal_cn1(runs,3,0.3,(4,9)))

    def test_only_internal_projection(self):
        rows = [('L',0,10,'x',0,10,True), ('A',10,15,'x',13,18,True),
                ('B',15,20,'x',22,27,True), ('R',20,30,'x',30,40,True)]
        self.assertEqual(node_regions(rows,10,20,details=True),
                         [('x',13,27,'A','B',13,27,('internal','A','B','.','.'))])

    def test_cached_ins_exterior_nodes_are_rejected(self):
        from anchor_union_region import ins_region
        source = {'L':[('s','c',0,10,'>')], 'R':[('s','c',20,30,'>')]}
        target = {'L':[('t','x',0,10,'>')], 'R':[('t','x',10,20,'>')]}
        windows, state, _ = ins_region(dict(id='u',start=10,end=20),source,{'t':target})
        self.assertEqual((windows,state),([], 'no_internal_anchor'))

    def test_reverse_and_repeated_paths(self):
        hits = [('A',0,100,'chr',p,p+100,False) for p in (100,500)]
        self.assertEqual([w[1:3] for w in node_regions(hits,10,30)],
                         [(170,190),(570,590)])

    def test_merged_gap_can_cover_target_or_breakpoint(self):
        # A 3 bp gap is mergeable for a 6 bp motif. The distant run is longer.
        hits = [[(0,5),(9,14)],[(50,55),(56,61),(62,67)]]
        for module in (vntr_fun,vnre_fun_moti):
            for core in ((7,7),(6,9)):
                self.assertEqual(module.cal_cn1(hits,6,0.3,core)[:3],(2,0,14))
            for core in ((15,15),(15,50),(50,50)):
                self.assertIsNone(module.cal_cn1(hits,6,0.3,core))

    def test_no_jump_to_longer_neighbor(self):
        runs = [[(3,5),(6,8)],[(40,42),(43,45),(46,48),(49,51)]]
        for module in (vntr_fun,vnre_fun_moti):
            self.assertEqual(module.cal_cn1(runs,3,0.3,(4,7))[:3], (2,3,8))
            self.assertIsNone(module.cal_cn1(runs,3,0.3,(9,40)))

    def test_maximum_only_at_one_position(self):
        hits = [('x',5,13,4,'a'),('x',4,19,7,'b')]
        self.assertEqual(select_call(hits),'b')
        self.assertIsNone(select_call(hits+[('x',22,52,10,'c')]))
        self.assertIsNone(select_call(hits+[('y',4,19,10,'c')]))

    def test_expansion_with_larger_neighbor_on_both_strands(self):
        import tempfile
        import pysam
        from recount_other_reference import count_windows

        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            fasta = root / 'q.fa'
            seq = 'T'*30 + 'CAG'*4 + 'T'*10 + 'CAG'*12 + 'T'*20
            fasta.write_text('>x\n' + seq + '\n')
            pysam.faidx(str(fasta))
            rows = [{0:'id', '1':'id', '2':0, '3':0, '5':motif, '12':'window',
                     '13':'window', 'chr':'x', 'corres_path':i, 'core':(31,40)}
                    for i,motif in enumerate(('CAG','CTG'))]
            calls,_ = count_windows(rows, {i:{'window':20} for i in range(2)},
                                    {i:{'window':90} for i in range(2)}, fasta,
                                    Path(__file__).resolve().parents[1]/'scripts/legacy',
                                    root/'test.END','q')
            for call in calls:
                self.assertEqual((int(call[2]),int(call[5]),int(call[6])), (4,31,42))
