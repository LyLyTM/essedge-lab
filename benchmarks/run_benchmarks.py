"""Benchmark tables for essedge-lab (exact censuses + structured families).

Run: python3 -m benchmarks.run_benchmarks
All numbers are exact counts / Fraction means over the stated census;
no sampling.  Proxy quantities (Dijkstra relaxation counts, batch
rounds) are labelled as proxies -- they are not the paper's algorithm.
"""
import math
from collections import Counter
from fractions import Fraction

from essedge.core import (
    batch_certification_rounds, census, complete_digraph,
    contract_zero_sccs, count_shortest_paths, counts, dijkstra_relaxations,
    essential_edges, fast_counts_int, greedy_certificate, grid_dag,
    has_zero_cycle, johnson_potentials, layered_tie_graph,
    lex_strictly_essential, min_certificate_size, strictly_essential_edges,
    zero_cycle_chain,
)


def fmt(x):
    return f"{float(x):.4f}"


def table1_census():
    print("## 1. Census m / m* / m0 (mỗi cặp có hướng: vắng hoặc trọng số trong tập)")
    print("| n | trọng số | #đồ thị | E[m] | E[m*] | E[m0] | m0=0,m>0 | chu trình 0 | max(m*-m0) | m*=m |")
    print("|---|---|---|---|---|---|---|---|---|---|")
    for n, opts in [(3, [0, 1, 2]), (4, [0, 1]), (4, [1, 2])]:
        tot = sm = ss = s0 = m0z = zc = gap = alle = 0
        for e in census(n, opts):
            tot += 1
            m, ms, m0, z = fast_counts_int(n, e)
            sm += m; ss += ms; s0 += m0; zc += z
            gap = max(gap, ms - m0)
            m0z += (m0 == 0 and m > 0)
            alle += (ms == m and m > 0)
        print(f"| {n} | {opts} | {tot} | {fmt(Fraction(sm, tot))} | "
              f"{fmt(Fraction(ss, tot))} | {fmt(Fraction(s0, tot))} | {m0z} | "
              f"{zc} | {gap} | {alle} |")
    print()


def table2_families():
    print("## 2. Họ cấu trúc: hoà và chu trình 0 tách m* khỏi m0")
    print("| họ | n | m | m* | m0 |")
    print("|---|---|---|---|---|")
    rows = []
    for n in (4, 6, 8):
        rows.append((f"đầy đủ w=0", n, complete_digraph(n, 0)))
        rows.append((f"đầy đủ w=1", n, complete_digraph(n, 1)))
    for layers, width in [(3, 3), (4, 3), (5, 4), (6, 5)]:
        n, e = layered_tie_graph(layers, width)
        rows.append((f"lớp {layers}x{width} + cạnh tắt hoà", n, e))
    for k in (3, 5, 7):
        n, e = grid_dag(k)
        rows.append((f"lưới DAG {k}x{k}", n, e))
    for n in (5, 8, 10):
        nn, e = zero_cycle_chain(n)
        rows.append(("chu trình 0 + dây cung 0", nn, e))
    for name, n, e in rows:
        m, ms, m0 = counts(n, e)
        print(f"| {name} | {n} | {m} | {ms} | {m0} |")
    print()


def table3_propagation():
    print("## 3. Proxy lan truyền: relaxations Dijkstra mọi nguồn, mọi cạnh vs chỉ cạnh thiết yếu")
    print("| trường hợp | relax mọi cạnh | relax chỉ m* | n^2+n·m* (cận abstract) | n^3 |")
    print("|---|---|---|---|---|")
    cases = [("đầy đủ w=0, n=8", 8, complete_digraph(8, 0)),
             ("lớp 6x5", *layered_tie_graph(6, 5)),
             ("lưới 7x7", *grid_dag(7)),
             ("chu trình 0, n=10", *zero_cycle_chain(10))]
    for name, n, e in cases:
        ess = essential_edges(n, e)
        r_all = sum(dijkstra_relaxations(n, e, s)[1] for s in range(n))
        r_ess = sum(dijkstra_relaxations(n, e, s, ess)[1] for s in range(n))
        print(f"| {name} | {r_all} | {r_ess} | {n*n + n*len(ess)} | {n**3} |")
    tot = rall = ress = 0
    for e in census(3, [0, 1, 2]):
        tot += 1
        ess = essential_edges(3, e)
        for s in range(3):
            rall += dijkstra_relaxations(3, e, s)[1]
            ress += dijkstra_relaxations(3, e, s, ess)[1]
    print(f"| census n=3 {{0,1,2}} (TB/đồ thị) | {fmt(Fraction(rall, tot))} | "
          f"{fmt(Fraction(ress, tot))} | - | - |")
    print()


def table4_certificates():
    print("## 4. Chứng chỉ subgraph giữ APSP (census n=3, trọng số {0,1,2})")
    tot = smin = sgreedy = sms = sm0 = min_eq_m0 = min_lt_ms = greedy_gt = 0
    for e in census(3, [0, 1, 2]):
        tot += 1
        _, ms, m0, _ = fast_counts_int(3, e)
        mc = min_certificate_size(3, e)
        g = len(greedy_certificate(3, e))
        smin += mc; sgreedy += g; sms += ms; sm0 += m0
        min_eq_m0 += mc == m0
        min_lt_ms += mc < ms
        greedy_gt += g > mc
    print(f"- E[chứng chỉ nhỏ nhất] = {fmt(Fraction(smin, tot))}, "
          f"E[greedy] = {fmt(Fraction(sgreedy, tot))}, "
          f"E[m*] = {fmt(Fraction(sms, tot))}, E[m0] = {fmt(Fraction(sm0, tot))}")
    print(f"- chứng chỉ nhỏ nhất = m0 ở {min_eq_m0}/{tot}; < m* ở {min_lt_ms}/{tot}; "
          f"greedy tệ hơn tối ưu ở {greedy_gt}/{tot}")
    print()


def table5_lexicographic():
    print("## 5. Tái trọng số từ điển: max-hop strict = m0, min-hop strict = m* (census n=3)")
    for opts in ([1, 2], [0, 1], [0, 1, 2]):
        tot = skip = bad_max = bad_min = 0
        for e in census(3, opts):
            if lex_strictly_essential(3, e, False) != essential_edges(3, e):
                bad_min += 1
            if has_zero_cycle(3, e):
                skip += 1
                continue
            tot += 1
            if lex_strictly_essential(3, e, True) != strictly_essential_edges(3, e):
                bad_max += 1
        print(f"- trọng số {opts}: max-hop != m0 ở {bad_max}/{tot} đồ thị không chu trình 0 "
              f"(bỏ {skip} có chu trình 0); min-hop != m* ở {bad_min}/{tot + skip}")
    print()


def table6_contraction():
    print("## 6. Co SCC chi phí 0 (census n=3, trọng số {0,1,2})")
    tot = snq = sm0 = sm0q = smsq = zc = 0
    for e in census(3, [0, 1, 2]):
        tot += 1
        _, _, m0, z = fast_counts_int(3, e)
        nq, eq, _ = contract_zero_sccs(3, e)
        _, msq, m0q = counts(nq, eq) if nq > 1 else (0, 0, 0)
        snq += nq; sm0 += m0; sm0q += m0q; smsq += msq; zc += z
    print(f"- E[n thương] = {fmt(Fraction(snq, tot))}, E[m0] = {fmt(Fraction(sm0, tot))}, "
          f"E[m0 thương] = {fmt(Fraction(sm0q, tot))}, E[m* thương] = {fmt(Fraction(smsq, tot))}, "
          f"có chu trình 0: {zc}/{tot}")
    print()


def table7_perturbation():
    print("## 7. Nhạy cảm: đổi trọng số một cạnh +-1 (census n=3 {0,1,2}, mọi cạnh/mọi hướng)")
    tot = 0
    dms, dm0 = Counter(), Counter()
    for e in census(3, [0, 1, 2]):
        if not e:
            continue
        _, ms, m0, _ = fast_counts_int(3, e)
        for k in list(e):
            for delta in (1, -1):
                if e[k] + delta < 0:
                    continue
                e2 = dict(e)
                e2[k] += delta
                _, ms2, m02, _ = fast_counts_int(3, e2)
                tot += 1
                dms[ms2 - ms] += 1
                dm0[m02 - m0] += 1
    print(f"- {tot} nhiễu; Δm*: {sorted(dms.items())}; Δm0: {sorted(dm0.items())}")
    print()


def table8_path_counting():
    print("## 8. Số đường ngắn nhất đơn (oracle liệt kê) khi m0 = 0")
    print("| họ | n | m | m* | m0 | #đường ngắn nhất 0->n-1 |")
    print("|---|---|---|---|---|---|")
    for n in range(2, 8):
        e = complete_digraph(n, 0)
        m, ms, m0 = counts(n, e)
        print(f"| đầy đủ w=0 | {n} | {m} | {ms} | {m0} | {count_shortest_paths(n, e, 0, n - 1)} |")
    for layers, width in [(3, 3), (4, 3)]:
        n, e = layered_tie_graph(layers, width)
        m, ms, m0 = counts(n, e)
        print(f"| lớp {layers}x{width} | {n} | {m} | {ms} | {m0} | "
              f"{count_shortest_paths(n, e, 0, n - 1)} |")
    n, e = grid_dag(4)
    m, ms, m0 = counts(n, e)
    print(f"| lưới 4x4 | {n} | {m} | {ms} | {m0} | {count_shortest_paths(n, e, 0, n - 1)} |")
    print()


def table9_batch_and_sorting():
    print("## 9. Proxy chứng nhận theo lô + chi phí sắp xếp cạnh")
    for opts in ([0, 1, 2], [0, 1, 2, 3]):
        c = Counter()
        for e in census(3, opts):
            r, _ = batch_certification_rounds(3, e)
            c[r] += 1
        print(f"- census n=3 trọng số {opts}: phân phối số vòng {sorted(c.items())}")
    print("| họ | m | m·log2(m) | n^2+n·m* |")
    print("|---|---|---|---|")
    for name, n, e in [("đầy đủ w=0, n=8", 8, complete_digraph(8, 0)),
                       ("lớp 6x5", *layered_tie_graph(6, 5)),
                       ("lưới 7x7", *grid_dag(7)),
                       ("chu trình 0, n=10", *zero_cycle_chain(10))]:
        m, ms, _ = counts(n, e)
        print(f"| {name} | {m} | {m * math.log2(max(m, 2)):.1f} | {n*n + n*ms} |")
    print()


def table10_johnson():
    print("## 10. Trọng số âm không chu trình âm: thế Johnson giữ nguyên m*/m0 (census n=3 {-1,0,1,2})")
    tot = neg = sms = sm0 = 0
    potrange = Fraction(0)
    for e in census(3, [-1, 0, 1, 2]):
        pot = johnson_potentials(3, e)
        if pot is None:
            neg += 1
            continue
        tot += 1
        _, ms, m0 = counts(3, e)
        sms += ms; sm0 += m0
        potrange += max(pot) - min(pot)
    print(f"- hợp lệ {tot}, chu trình âm {neg}; E[m*] = {fmt(Fraction(sms, tot))}, "
          f"E[m0] = {fmt(Fraction(sm0, tot))}, E[khoảng thế] = {fmt(potrange / tot)}")
    print()


if __name__ == "__main__":
    table1_census()
    table2_families()
    table3_propagation()
    table4_certificates()
    table5_lexicographic()
    table6_contraction()
    table7_perturbation()
    table8_path_counting()
    table9_batch_and_sorting()
    table10_johnson()
