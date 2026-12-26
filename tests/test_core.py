import unittest
from fractions import Fraction

from essedge.core import (
    batch_certification_rounds, canonical_path, census, complete_digraph,
    contract_zero_sccs, count_shortest_paths, counts, dijkstra_relaxations,
    essential_edges, floyd, greedy_certificate, grid_dag, has_zero_cycle,
    johnson_potentials, layered_tie_graph, lex_distances,
    lex_strictly_essential, min_certificate_size, preserves_apsp,
    reweighted, strictly_essential_edges, zero_cycle_chain, zero_sccs,
)


class TestEssential(unittest.TestCase):
    def test_triangle_tie(self):
        # 0->2 direct weight 2 ties with 0->1->2: essential, not strict.
        e = {(0, 1): 1, (1, 2): 1, (0, 2): 2}
        self.assertEqual(counts(3, e), (3, 3, 2))

    def test_dominated_edge_not_essential(self):
        e = {(0, 1): 1, (1, 2): 1, (0, 2): 3}
        self.assertEqual(counts(3, e), (3, 2, 2))

    def test_zero_cycle_kills_m0(self):
        n, e = zero_cycle_chain(5)
        m, ms, m0 = counts(n, e)
        self.assertEqual(m0, 0)
        self.assertEqual(ms, m)
        self.assertTrue(has_zero_cycle(n, e))

    def test_complete_zero(self):
        for n in range(3, 7):
            e = complete_digraph(n, 0)
            self.assertEqual(counts(n, e), (n * (n - 1), n * (n - 1), 0))

    def test_complete_unit(self):
        # Direct edge weight 1 beats 2-hop weight 2: every edge strict.
        for n in range(2, 7):
            e = complete_digraph(n, 1)
            self.assertEqual(counts(n, e), (n * (n - 1),) * 3)

    def test_m0_subset_mstar(self):
        for e in census(3, [0, 1, 2]):
            self.assertTrue(strictly_essential_edges(3, e)
                            <= essential_edges(3, e))

    def test_essential_subgraph_preserves_apsp_census(self):
        for e in census(3, [0, 1, 2]):
            self.assertTrue(preserves_apsp(3, e, essential_edges(3, e)))

    def test_strict_subgraph_may_not_preserve(self):
        e = {(0, 1): 1, (1, 2): 1, (0, 2): 2}
        # Removing the tied direct edge keeps dist(0,2)=2 here...
        self.assertTrue(preserves_apsp(3, e, strictly_essential_edges(3, e)))
        # ...but with only the tied pair of routes it does not.
        e2 = {(0, 1): 0, (1, 0): 0, (1, 2): 1, (0, 2): 1}
        self.assertFalse(preserves_apsp(3, e2, strictly_essential_edges(3, e2)))


class TestContraction(unittest.TestCase):
    def test_zero_scc_merges_cycle(self):
        n, e = zero_cycle_chain(4)
        self.assertEqual(len(zero_sccs(n, e)), 1)
        nq, eq, _ = contract_zero_sccs(n, e)
        self.assertEqual((nq, eq), (1, {}))

    def test_no_zero_cycle_no_merge(self):
        e = {(0, 1): 1, (1, 2): 1, (2, 0): 1}
        self.assertEqual(len(zero_sccs(3, e)), 3)

    def test_quotient_distances_match(self):
        e = {(0, 1): 0, (1, 0): 0, (1, 2): 2, (0, 2): 5, (2, 3): 1, (0, 3): 9}
        nq, eq, comp = contract_zero_sccs(4, e)
        dq = floyd(nq, eq)
        d = floyd(4, e)
        for u in range(4):
            for v in range(4):
                self.assertEqual(d[u][v], dq[comp[u]][comp[v]])


class TestLexicographic(unittest.TestCase):
    def test_max_hop_prefers_more_hops(self):
        e = {(0, 1): 1, (1, 2): 1, (0, 2): 2}
        d = lex_distances(3, e, max_hop=True)
        self.assertEqual(d[0][2], (Fraction(2), 2))
        d = lex_distances(3, e, max_hop=False)
        self.assertEqual(d[0][2], (Fraction(2), 1))

    def test_max_hop_makes_tied_edge_nonessential(self):
        # Under max-hop, direct tied edge is no longer lex-shortest;
        # the two 1-edges become strictly essential in lex sense.
        e = {(0, 1): 1, (1, 2): 1, (0, 2): 2}
        self.assertEqual(lex_strictly_essential(3, e, max_hop=True),
                         {(0, 1), (1, 2)})


class TestCanonicalAndCounting(unittest.TestCase):
    def test_canonical_lexicographic(self):
        n, e = grid_dag(3)
        self.assertEqual(canonical_path(n, e, 0, 8), (0, 1, 2, 5, 8))

    def test_count_paths_grid(self):
        n, e = grid_dag(4)
        self.assertEqual(count_shortest_paths(n, e, 0, 15), 20)

    def test_unreachable(self):
        e = {(0, 1): 1}
        self.assertIsNone(canonical_path(3, e, 0, 2))
        self.assertEqual(count_shortest_paths(3, e, 0, 2), 0)


class TestPropagationProxy(unittest.TestCase):
    def test_restricted_propagation_same_distances_census(self):
        for e in census(3, [0, 1, 2]):
            ess = essential_edges(3, e)
            full = floyd(3, e)
            for s in range(3):
                dist, _ = dijkstra_relaxations(3, e, s, allowed=ess)
                self.assertEqual(dist, full[s])

    def test_restriction_never_more_relaxations(self):
        n, e = layered_tie_graph(4, 3)
        ess = essential_edges(n, e)
        for s in range(n):
            _, r_all = dijkstra_relaxations(n, e, s)
            _, r_ess = dijkstra_relaxations(n, e, s, allowed=ess)
            self.assertLessEqual(r_ess, r_all)


class TestCertificates(unittest.TestCase):
    def test_min_certificate_triangle(self):
        e = {(0, 1): 1, (1, 2): 1, (0, 2): 2}
        self.assertEqual(min_certificate_size(3, e), 2)

    def test_greedy_certificate_preserves(self):
        for e in census(3, [0, 1]):
            cert = greedy_certificate(3, e)
            self.assertTrue(preserves_apsp(3, e, cert))
            self.assertGreaterEqual(len(cert), min_certificate_size(3, e))

    def test_batch_rounds_bounded_by_distinct_weights(self):
        e = {(0, 1): 1, (1, 2): 2, (0, 2): 3}
        rounds, certified = batch_certification_rounds(3, e)
        self.assertEqual(rounds, 3)
        self.assertEqual(certified, 3)  # w=3 ties 1+2, essential


class TestJohnson(unittest.TestCase):
    def test_negative_edges_reweight_nonnegative(self):
        e = {(0, 1): -2, (1, 2): 3, (0, 2): 2, (2, 0): 4}
        pot = johnson_potentials(3, e)
        self.assertIsNotNone(pot)
        rw = reweighted(3, e, pot)
        self.assertTrue(all(w >= 0 for w in rw.values()))
        # Essentiality is invariant under potentials.
        self.assertEqual(essential_edges(3, e), essential_edges(3, rw))
        self.assertEqual(strictly_essential_edges(3, e),
                         strictly_essential_edges(3, rw))

    def test_negative_cycle_detected(self):
        e = {(0, 1): -2, (1, 0): 1}
        self.assertIsNone(johnson_potentials(2, e))


if __name__ == "__main__":
    unittest.main()


class TestFastPathAndLexIdentities(unittest.TestCase):
    def test_fast_counts_matches_oracle_census(self):
        from essedge.core import fast_counts_int
        for e in census(3, [0, 1, 2]):
            m, ms, m0, z = fast_counts_int(3, e)
            self.assertEqual((m, ms, m0), counts(3, e))
            self.assertEqual(z, has_zero_cycle(3, e))

    def test_max_hop_strict_equals_m0_without_zero_cycle(self):
        for e in census(3, [0, 1, 2]):
            if has_zero_cycle(3, e):
                continue
            self.assertEqual(lex_strictly_essential(3, e, True),
                             strictly_essential_edges(3, e))

    def test_min_hop_strict_equals_mstar(self):
        for e in census(3, [0, 1, 2]):
            self.assertEqual(lex_strictly_essential(3, e, False),
                             essential_edges(3, e))

    def test_m0_subset_of_every_certificate(self):
        for e in census(3, [0, 1]):
            self.assertGreaterEqual(min_certificate_size(3, e),
                                    len(strictly_essential_edges(3, e)))
