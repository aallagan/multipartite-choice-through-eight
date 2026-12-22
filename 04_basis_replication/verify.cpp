// Independent replication of Appendix B for 3 <= s <= n <= 8.
// Build with g++ -O3 -std=c++17 -fopenmp -ftrapv verify.cpp -o verify
// Run ./verify or ./verify reverse. No input files are needed.
// For a serial build omit -fopenmp. All certificate checks are mandatory.
#ifdef NDEBUG
#error Please enable assertions.
#endif
#include <bits/stdc++.h>

using namespace std;
bool reverseSizes = false;
int exact(int a, int b) {
  assert(b > 0 && a % b == 0);
  return a / b;
}
// Subsets use the low s bits. The first point is the highest of these bits.
// Within one cardinality, decreasing mask is increasing lexicographic order.
int pop(int x) { return __builtin_popcount(x); }
int bit(int x) { return __builtin_ctz(x); }
struct Bits {
  unsigned long long t[4];
  void add(int j) { t[j >> 6] |= 1ull << (j % 64); }
  void rem(Bits b) {
    for (int i = 0; i < 4; i++)
      t[i] &= ~b.t[i];
  }
};
Bits avoid1[256], above[256];
// For a dependent point i, d*x[i] = a[i][8] + sum a[i][j]*x[j] over free j.
struct Eq {
  int d = 1, a[8][9] = {}, free = 0;
};
struct Tree {
  int s, full, R[9] = {}, seq[256], N = 0;
  long long cnt[9] = {}, low[9] = {};
  Tree(int n) : s(n), full((1 << n) - 1) {
    for (int w = 2; w < s; w++)
      for (int j = full; j > 0; j--)
        if (pop(j) == (reverseSizes ? s + 1 - w : w))
          seq[N++] = j;
  }
  // compare against every tied row ordering. Cells ordered from highest to
  // lowest bits
  bool canon(int i, int left, int *cells, int nc) {
    if (!left)
      return true;
    int size = pop(R[i]);
    for (int l = left; l; l &= l - 1) {
      int j = bit(l), r = R[j];
      if (pop(r) != size)
        break;
      int z[8], nz = 0, pos = s, key = 0;
      for (int h = 0; h < nc; h++) {
        int a = cells[h] & r, b = cells[h] ^ a;
        if (a) {
          z[nz++] = a;
          int k = pop(a);
          pos -= k;
          key |= ((1 << k) - 1) << pos;
        }
        if (b) {
          z[nz++] = b;
          pos -= pop(b);
        }
      }
      if (key > R[i])
        return false;
      if (key == R[i] && !canon(i + 1, left ^ (1 << j), z, nz))
        return false;
    }
    return true;
  }
  // dictionary with nonbasic variables in columns, final column RHS. Bland
  // pivots, with all entries scaled by d.
  void test(int n, const Eq &e) {
    cnt[n]++;
    // Each row rules out the masks disjoint from it. Select the least surviving
    // mask, then discard every superset. This lists each minimal transversal
    // once.
    Bits ok = {~0ull, ~0ull, ~0ull, ~0ull};
    for (int i = 0; i < n; i++)
      ok.rem(avoid1[R[i]]);
    int T[80], m = 0;
    for (int i = 0; i < 4; i++)
      while (ok.t[i]) {
        int j = i * 64 + __builtin_ctzll(ok.t[i]);
        if (j > full)
          break;
        T[m++] = j;
        ok.rem(above[j]);
      }
    int a[9][82], id[80], basic[8], d = 1;
    for (int i = 0; i < s; i++) {
      basic[i] = m + i;
      a[i][m] = e.a[i][8];
      for (int j = 0; j < m; j++)
        a[i][j] = (T[j] >> i) & 1;
    }
    a[s][m] = 0;
    for (int j = 0; j < m; j++)
      a[s][j] = -1, id[j] = j;
    for (;;) {
      int c = -1;
      for (int j = 0; j < m; j++)
        if (a[s][j] < 0 && (c < 0 || id[j] < id[c]))
          c = j;
      if (c < 0)
        break;
      int k = -1;
      for (int i = 0; i < s; i++)
        if (a[i][c] > 0) {
          if (k < 0) {
            k = i;
            continue;
          }
          int v = a[i][m] * a[k][c] - a[k][m] * a[i][c];
          if (v < 0 || (!v && basic[i] < basic[k]))
            k = i;
        }
      assert(k >= 0);
      int p = a[k][c];
      for (int i = 0; i <= s; i++)
        if (i != k) {
          int v = a[i][c];
          if (v || p != d)
            for (int j = 0; j <= m; j++)
              a[i][j] = exact(p * a[i][j] - v * a[k][j], d);
          a[i][c] = -v;
        }
      a[k][c] = d;
      d = p;
      swap(id[c], basic[k]);
      assert(d > 0 && d <= 76);
    }
    // Reconstruct both witnesses on the original incidence matrix, without
    // using tableau entries as a substitute for the feasibility inequalities.
    int dual[8] = {}, cost = 0;
    for (int j = 0; j < m; j++)
      if (id[j] >= m)
        dual[id[j] - m] = a[s][j];
    for (int i = 0; i < s; i++) {
      assert(dual[i] >= 0);
      cost += dual[i] * e.a[i][8];
    }
    for (int j = 0; j < m; j++) {
      int u = 0;
      for (int t = T[j]; t; t &= t - 1)
        u += dual[bit(t)];
      assert(u >= d);
    }
    int loads[8] = {}, tot = 0;
    for (int i = 0; i < s; i++)
      if (basic[i] < m) {
        assert(a[i][m] >= 0);
        tot += a[i][m];
        for (int t = T[basic[i]]; t; t &= t - 1)
          loads[bit(t)] += a[i][m];
      }
    for (int i = 0; i < s; i++)
      assert(loads[i] <= d * e.a[i][8]);
    assert(tot == a[s][m] && tot == cost);
    if (tot * 2 * (n - 2) < (n - 1) * e.d * d) {
      low[n]++;
      assert(n == s);
      int kap = 8;
      for (int j = 0; j < m; j++)
        kap = min(kap, pop(T[j]));
      int mass = 0;
      for (int i = 0; i < s; i++)
        mass += e.a[i][8];
      assert(d * mass == kap * tot);
      // Compare the actual rows up to point permutation with the stated
      // designs.
      vector<string> blocks;
      if (kap == 2)
        for (int j = 0; j < s; j++)
          blocks.push_back(string(1, 'a' + j));
      else if (s == 7)
        blocks = {"abc", "ade", "afg", "bdf", "beg", "cdg", "cef"};
      else if (s == 8)
        blocks = {"abg", "abh", "cdgh", "efgh", "acf", "ade", "bce", "bdf"};
      assert(int(blocks.size()) == s);
      vector<int> names(s);
      iota(names.begin(), names.end(), 0);
      bool same = false;
      do {
        same = true;
        for (auto &block : blocks) {
          int row = full;
          for (char c : block)
            row ^= 1 << names[c - 'a'];
          if (find(R, R + s, row) == R + s) {
            same = false;
            break;
          }
        }
        if (same)
          break;
      } while (next_permutation(names.begin(), names.end()));
      assert(same);
#pragma omp critical
      {
        cerr << "low " << s << "," << n << " P=" << tot << "/" << d * e.d
             << " rows ";
        for (int j = 0; j < n; j++)
          cerr << R[j] << " ";
        cerr << "\n";
      }
      assert(tot * 2 * (n - 1) == n * e.d * d);
    }
  }
  // The extra rows are ordered only relative to other extra rows.
  void ext(int n, const Eq &e, int st) {
    test(n, e);
    if (n == 8)
      return;
    for (int j = st; j < N; j++) {
      int r = seq[j];
      bool yes = true;
      for (int i = 0; i < n; i++) {
        int v = r & R[i];
        if (v == r || v == R[i]) {
          yes = false;
          break;
        }
      }
      if (!yes)
        continue;
      int v = 0;
      for (int l = r; l; l &= l - 1)
        v += e.a[bit(l)][8];
      if (v < e.d)
        continue;
      R[n] = r;
      ext(n + 1, e, j + 1);
    }
  }
  // Eliminate a free variable. Reject dependence or an affine expression
  // whose range on the free unit cube misses the open interval (0,1).
  bool add(Eq const &e, Eq &f, int r) {
    int row[9] = {};
    row[8] = -e.d;
    for (int l = r; l; l &= l - 1) {
      auto b = e.a[bit(l)];
      for (int j = 0; j <= 8; j++)
        row[j] += b[j];
    }
    int k = -1;
    for (int l = e.free; l; l &= l - 1)
      if (row[bit(l)]) {
        k = bit(l);
        break;
      }
    if (k < 0)
      return false;
    int sign = row[k] > 0 ? 1 : -1;
    f.d = abs(row[k]);
    assert(f.d <= 76);
    f.free = e.free ^ (1 << k);
    int cols = f.free | 256;
    for (int i = 0; i < s; i++) {
      int b = e.a[i][k] * sign, lo = 0, hi = 0;
      for (int l = cols; l; l &= l - 1) {
        int t = bit(l), v = exact(f.d * e.a[i][t] - b * row[t], e.d);
        f.a[i][t] = v;
        if (t == 8)
          lo += v, hi += v;
        else if (v > 0)
          hi += v;
        else
          lo += v;
      }
      if (lo >= f.d || hi <= 0)
        return false;
    }
    return true;
  }
  // br marks the least significant bit of each equal-column cell.
  // Push all points in a proposed row to the first positions of their cells.
  int norm(int r, int breaks) {
    int key = 0;
    while (breaks) {
      int v = breaks & -breaks;
      breaks -= v;
      int up = breaks ? (breaks & -breaks) : (1 << s);
      int count = pop(r & (up - v));
      key |= up - (up >> count);
    }
    return key;
  }
  struct Job {
    int i, br;
    Eq e;
    vector<int> cand, rows;
  };
  void run(int i, int br, Eq const &e, vector<int> const &cand,
           vector<Job> *jobs = nullptr) {

    if (i == s) {
      ext(i, e, 0);
      return;
    }
    if (i == 4 && jobs) {
      jobs->push_back({i, br, e, cand, vector<int>(R, R + i)});
      return;
    }
    for (int j = 0; j < (int)cand.size(); j++) {
      int r = cand[j];
      if (((r & ~(r >> 1)) & ~(br >> 1) & (full >> 1)))
        continue;
      int nb = br | ((r ^ (r << 1)) & full);

      if (i == s - 1 && nb != full)
        continue;
      Eq f;
      if (!add(e, f, r))
        continue;
      R[i] = r;
      if (!canon(0, (1 << (i + 1)) - 1, &full, 1))
        continue;
      if (i + 1 == s) {
        assert(!f.free);
        for (int u = 0; u < s; u++) {
          int sum = 0;
          for (int l = R[u]; l; l &= l - 1)
            sum += f.a[bit(l)][8];
          assert(sum == f.d && f.a[u][8] > 0 && f.a[u][8] < f.d);
        }
        ext(s, f, 0);
        continue;
      }
      vector<int> next;
      next.reserve(cand.size());
      for (int h = j + 1; h < (int)cand.size(); h++) {
        int t = cand[h];
        if ((r & t) == r || (r & t) == t)
          continue;
        if (pop(t) == pop(r) && norm(t, br) > r)
          continue;
        next.push_back(t);
      }
      if ((int)next.size() >= s - i - 1)
        run(i + 1, nb, f, next, jobs);
    }
  }
};
int main(int ac, char **av) {
  for (int i = 0; i < 256; i++)
    for (int j = 0; j < 256; j++) {
      if (!(i & j))
        avoid1[i].add(j);
      if ((i & j) == i)
        above[i].add(j);
    }
  reverseSizes = ac == 2 && string(av[1]) == "reverse";
  if (ac > 1 && !reverseSizes)
    return 2;
  cerr << "Order by " << (reverseSizes ? "decreasing" : "increasing")
       << " cardinality\n";
  long long count = 0;
  for (int s = 3; s <= 8; s++) {
    Tree t(s);
    Eq e;
    e.free = t.full;
    for (int i = 0; i < s; i++)
      e.a[i][i] = 1;
    // Split the search into tasks after four independent rows.
    vector<Tree::Job> jobs;
    t.run(0, 1, e, vector<int>(t.seq, t.seq + t.N), &jobs);
#pragma omp parallel for schedule(dynamic, 1)
    for (int i = 0; i < (int)jobs.size(); i++) {
      auto &j = jobs[i];
      Tree a(s);
      copy(j.rows.begin(), j.rows.end(), a.R);
      a.run(j.i, j.br, j.e, j.cand);
#pragma omp critical
      {
        for (int k = 0; k <= 8; k++) {
          t.cnt[k] += a.cnt[k];
          t.low[k] += a.low[k];
        }
      }
    }
    for (int k = s; k <= 8; k++) {
      cerr << "s,n=" << s << "," << k << " count " << t.cnt[k] << " low "
           << t.low[k] << endl;
      count += t.cnt[k];
      assert(t.low[k] == (s == k ? 1 + (s >= 7) : 0));
    }
  }
  cerr << "Total " << count << endl;
  assert(count == 9907594);
}
