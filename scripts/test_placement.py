import sys, os, unittest
sys.path.insert(0, os.path.dirname(os.path.dirname(__file__)))
import bbg_sv_placement as p
TXT="""G[Capra hircus]
Reference X NC_1  (minus strand) from: 300 to: 100
mRNA  XM_1.1, 3 exons
Exon table for  mRNA  XM_1.1 and protein XP_1.1
a\tb
------
300-280\t300-280\t1-21
250-240\t250-240\t51-61
150-100\t150-100\t151-201
"""
class T(unittest.TestCase):
    def test_parse(self):
        s,t=p.parse_gene_table(TXT); self.assertEqual(s,"-"); self.assertEqual(t["XM_1.1"],[(100,150),(240,250),(280,300)])
    def test_minus_orientation(self):
        _,t=p.parse_gene_table(TXT); e=t["XM_1.1"]
        self.assertEqual(p.place(e,260,270,"-"),"intron_1_of_2")   # between 280-300 and 240-250 = first intron in tx orientation
        self.assertEqual(p.place(e,160,170,"-"),"intron_2_of_2")
        self.assertEqual(p.place(e,245,245,"-"),"EXON_OVERLAP")
        self.assertEqual(p.place(e,10,20,"-"),"OUTSIDE_TRANSCRIPT")
    def test_plus(self):
        self.assertEqual(p.place([(10,20),(40,50),(70,80)],60,60,"+"),"intron_2_of_2")
unittest.main()
