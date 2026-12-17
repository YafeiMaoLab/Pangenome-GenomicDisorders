import random
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "workflow/scripts"))
from refine_alignment import align, bounds, refine_once


def paf(ql, qs, qe, tl, ts, te):
    return "Q {} {} {} - T {} {} {}".format(ql, qs, qe, tl, ts, te).split()


class TestRefinement(unittest.TestCase):
    def test_single_round_preserves_split_and_original_coordinates(self):
        initial = paf(50200, 100, 50100, 101000, 300, 100300)
        seen = []

        def remap(row):
            seen.append(row)
            return [paf(50000, 0, 20000, 100000, 50000, 70000),
                    paf(50000, 30000, 50000, 100000, 25000, 45000)]

        result = refine_once([initial, initial], remap)
        self.assertEqual(seen, [initial])
        self.assertEqual({bounds(r) for r in result}, {
            ("Q", 100, 20100, "T", 50300, 70300),
            ("Q", 30100, 50100, "T", 25300, 45300)})
        self.assertTrue(all((r[1], r[6]) == ("50200", "101000") for r in result))
        self.assertEqual(refine_once([initial], lambda _: []), [initial])

    def test_similar_spans_skip_realign(self):
        hit = paf(50000, 0, 40000, 50000, 0, 50000)
        def unexpected(_):
            self.fail("An 80% length ratio should skip local realignment")
        self.assertEqual(refine_once([hit], unexpected), [hit])

    def test_real_mappers(self):
        rng = random.Random(42)
        seq = "".join(rng.choices("ACGT", k=50000))
        rev = seq.translate(str.maketrans("ACGT", "TGCA"))[::-1]
        with tempfile.TemporaryDirectory() as tmp:
            target, query, mask = [Path(tmp)/s for s in ("t.fa","q.fa","mask")]
            target.write_text(">T:1-100000\n"+"N"*20000+seq+"N"*30000+"\n")
            query.write_text(">Q:1-50000\n"+seq+"\n>R:1-50000\n"+rev+"\n")
            mask.write_text("AAAAAAAAAAAAAAA\n")
            opts = "-c --eqx -A 5 -B 4 -O 40 -E 1 -s 3000 -t 1".split()
            for tool, extra in [("minimap2", []), ("minimap2", ["-r","1000,1000","-P"]),
                                ("winnowmap", ["-k","15","-W",str(mask)])]:
                with self.subTest(tool=tool, extra=extra):
                    rows = align(tool, target, query, opts+extra)
                    self.assertEqual({(r[0], r[4]) for r in rows},
                                     {("Q:1-50000","+"),("R:1-50000","-")})
                    for r in rows:
                        self.assertEqual(r[5:9], ["T:1-100000","100000","20000","70000"])
                        self.assertIn("cg:Z:50000=",r)


if __name__ == "__main__":
    unittest.main()

