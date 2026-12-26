"""10e 的相邻位置、峰强度和候选归属测试。只用合成记录。"""
import unittest
from score import match, strength, assignment


class Evidence(unittest.TestCase):
    def test_exact_anchor(self):
        site = dict(anchor="31", projected_10="31", tier="T1", tools="a;b", intervals="22-42")
        self.assertEqual(match([site],31),("T1","a;b"))
        self.assertEqual(match([site],30)[0],"NEAR_1NT")
        self.assertEqual(match([site],32)[0],"NEAR_1NT")
        self.assertEqual(match([site],40)[0],"REGION_ONLY")
        self.assertEqual(match([site],45)[0],"PARE_ONLY")
        with self.assertRaises(ValueError):
            match([site, site],31)

    def test_unique_peak(self):
        self.assertEqual(strength("T1",0,2,2),"E1")
        self.assertEqual(strength("T2",1,2,2),"E1")
        self.assertEqual(strength("T1",0,2,3),"E2")
        self.assertEqual(strength("T1",3,2,2),"E2")
        self.assertEqual(strength("T1",0,0,2),"E3")
        self.assertEqual(strength("NEAR_1NT",0,200,200),"E3")

    def test_family(self):
        a = {q:dict(families=f) for q,f in zip("abcd",["A","A","","A,B"])}
        self.assertEqual(assignment({"a"},a),"UNIQUE_QUERY")
        self.assertEqual(assignment({"a","b"},a),"SHARED_FAMILY")
        self.assertEqual(assignment({"a","c"},a),"SHARED_SET")
        self.assertEqual(assignment({"a","d"},a),"SHARED_SET")


if __name__ == "__main__":
    unittest.main()
