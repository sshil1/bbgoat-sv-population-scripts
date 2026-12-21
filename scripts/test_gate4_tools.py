import os, sys, tempfile, unittest
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import bbg_gate4_tools as g

def mk(n_loci, seed):
    return np.random.RandomState(seed)

def indiv(r, p, n):                      # genotype 0/1/2 under HWE with alt freq p
    return (r.rand(n) < p).astype(np.int8) + (r.rand(n) < p).astype(np.int8)

class TestKing(unittest.TestCase):
    def setUp(self):
        r = np.random.RandomState(1); n = 20000
        self.p = r.uniform(0.2, 0.8, n)
        self.a = indiv(r, self.p, n); self.b = indiv(r, self.p, n)
        # child: one allele from parent a, one random
        pa = np.where(self.a == 2, 1, np.where(self.a == 0, 0, (r.rand(n) < 0.5).astype(int)))
        self.child = (pa + (r.rand(n) < self.p)).astype(np.int8)
    def test_identical_is_half(self):
        G = np.vstack([self.a, self.a]); K, N = g.king_robust(G)
        self.assertAlmostEqual(K[0, 1], 0.5, places=6)
    def test_unrelated_near_zero(self):
        K, _ = g.king_robust(np.vstack([self.a, self.b])); self.assertLess(abs(K[0, 1]), 0.03)
    def test_parent_child_quarter_no_opposite_hom(self):
        K, _ = g.king_robust(np.vstack([self.a, self.child])); self.assertAlmostEqual(K[0, 1], 0.25, delta=0.03)
        self.assertEqual(g.opposite_hom(self.a, self.child)[0], 0)
    def test_missing_excluded(self):
        G = np.vstack([self.a, self.a]).copy(); G[1, :5000] = -1
        K, N = g.king_robust(G); self.assertAlmostEqual(K[0, 1], 0.5, places=6); self.assertEqual(N[0, 1], 15000)
    def test_opposite_hom_counts(self):
        x = np.array([0, 2, 1, -1, 0], dtype=np.int8); y = np.array([2, 2, 1, 0, 2], dtype=np.int8)
        self.assertEqual(g.opposite_hom(x, y), (2, 4))      # (opposite hom, loci interpretable in both)

class TestIO(unittest.TestCase):
    def w(self, p, s):
        os.makedirs(os.path.dirname(p), exist_ok=True); open(p, "w").write(s)
    def test_load_gt_codes(self):
        d = tempfile.mkdtemp(); p = d + "/a.gt.tsv"
        self.w(p, "c1\t1\tA\tT\t0/0\tPASS\nc1\t2\tA\tT\t0/1\tPASS\nc1\t3\tA\tT\t1/1\tPASS\nc1\t4\tA\tT\t0/1\tGQ\nc1\t5\tA\tT\t.\tUNMATCHED,NO_VALID_GT\nc1\t6\tA\tT\t1|0\tPASS\n")
        keys, codes = g.load_gt(p)
        self.assertEqual(list(codes), [0, 1, 2, -1, -1, 1]); self.assertEqual(len(keys), 6)
    def test_matrix_rejects_locus_mismatch(self):
        d = tempfile.mkdtemp()
        self.w(d + "/a.gt.tsv", "c1\t1\tA\tT\t0/0\tPASS\n"); self.w(d + "/b.gt.tsv", "c1\t2\tA\tT\t0/0\tPASS\n")
        with self.assertRaises(SystemExit): g.build_matrix(d, ["a", "b"])
    def test_read_king(self):
        d = tempfile.mkdtemp(); p = d + "/k.kin0"
        self.w(p, "#FID1\tIID1\tFID2\tIID2\tNSNP\tHETHET\tIBS0\tKINSHIP\n1\tx\t2\ty\t100\t0.1\t0.001\t0.24\n")
        k = g.read_king(p); self.assertAlmostEqual(k[frozenset(("x", "y"))][0], 0.24); self.assertAlmostEqual(k[frozenset(("x", "y"))][1], 0.001)

class TestSecurity(unittest.TestCase):
    def test_traversal_names_rejected(self):
        for bad in ["../x", "a/b", "a b", "", "x;y"]:
            with self.assertRaises(SystemExit): g.safe_name(bad)
        self.assertEqual(g.safe_name("Hir_13_m_"), "Hir_13_m_")
    def test_matrix_rejects_traversal(self):
        with self.assertRaises(SystemExit): g.build_matrix(tempfile.mkdtemp(), ["../etc"])

class TestCompare(unittest.TestCase):
    def test_tier_classes_and_summary(self):
        names = ["d1", "d2", "s1", "s2"]; tier = {"d1": "deep", "d2": "deep", "s1": "setII", "s2": "setII"}
        K = np.array([[.5, .25, 0, 0], [.25, .5, 0, .01], [0, 0, .5, .2], [0, .01, .2, .5]])
        king = {frozenset(("d1", "d2")): (0.24, 0.0), frozenset(("s1", "s2")): (0.22, 0.01)}
        rows, summ = g.compare(names, K, tier, king)
        cls = {r["pair"]: r["class"] for r in rows}
        self.assertEqual(cls["d1|d2"], "deep-deep"); self.assertEqual(cls["s1|s2"], "setII-setII")
        self.assertEqual(summ["background"]["deep-setII"]["n"], 4)             # unrelated pairs across tiers
        self.assertAlmostEqual(summ["related"]["all"]["mean_diff"], ((0.25 - 0.24) + (0.2 - 0.22)) / 2, places=6)
    def test_unmatched_names_reported(self):
        names = ["d1", "s1"]; K = np.eye(2) * .5
        _, summ = g.compare(names, K, {"d1": "deep", "s1": "setII"}, {frozenset(("d1", "zz")): (0.2, 0.0)})
        self.assertEqual(summ["king_pairs_missing_animal"], 1)

if __name__ == "__main__":
    unittest.main()
