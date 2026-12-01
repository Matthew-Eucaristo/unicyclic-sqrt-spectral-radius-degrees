import unittest

import verify


class TestUnicyclicSqrtSpectralRadius(unittest.TestCase):
    def test_upper_endpoint_k5_to_k12(self):
        for k in [5, 6, 7, 8, 10, 11, 12]:
            for m in [4, 6]:
                edges, side_A, y = verify.build_theorem_graph(k, m, k - 1)
                verify.verify_unicyclic_eigenvector(edges, side_A, y, k, m, k - 1)

    def test_upper_half_k5_to_k15(self):
        for k in [5, 6, 7, 8, 10, 11, 12, 13, 14, 15]:
            r_lo = (k + 2) // 2
            for r in range(r_lo, k):
                edges, side_A, y = verify.build_theorem_graph(k, 4, r)
                verify.verify_unicyclic_eigenvector(edges, side_A, y, k, 4, r)

    def test_complete_small_k_cases(self):
        for k, r in [(6, 3), (8, 4)]:
            edges, side_A, y = verify.build_theorem_graph(k, 4, r)
            verify.verify_unicyclic_eigenvector(edges, side_A, y, k, 4, r)
        verify.verify_k7_r3_witness()


if __name__ == "__main__":
    unittest.main()
