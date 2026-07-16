#include <ginac/ginac.h>
#include <ginac/parser.h>
#include <libnormaliz/libnormaliz.h>

#include <algorithm>
#include <cassert>
#include <cstring>
#include <fstream>
#include <iostream>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

using namespace GiNaC;
using namespace std;

#undef minor
#undef major

typedef vector<symbol> symvector;

class PolyexpError : public runtime_error {
    public:
    explicit PolyexpError(const string &message) : runtime_error(message) {}
};

static ex
readfile(const char *filename, parser &reader)
{
    if (strcmp(filename, "-") == 0) {
        return reader(cin);
    }
    ifstream input(filename);
    if (!input) {
        throw PolyexpError("the file was not found");
    }
    return reader(input);
}

static symvector
symbolsequence(const char *prefix, int n)
{
    symvector x(n);
    for (int i = 0; i < n; i++) {
        ostringstream name;
        name << prefix << i + 1;
        x[i] = symbol(name.str());
    }
    return x;
}

static ex
normalize_productrules(const ex &productrules)
{
    lst rules;
    for (unsigned i = 0; i < productrules.nops(); i++) {
        const ex &r = productrules.op(i);
        if (r.nops() != 2) {
            throw PolyexpError("invariant rule must have two elements");
        }
        rules.append(r.op(0) == r.op(1));
    }
    return rules;
}

static matrix
minor_matrix(const matrix &m, unsigned row, unsigned col)
{
    matrix result(m.rows() - 1, m.cols() - 1);
    for (unsigned i = 0; i < m.rows() - 1; i++)
    for (unsigned j = 0; j < m.cols() - 1; j++) {
        result(i, j) = m(i < row ? i : i + 1, j < col ? j : j + 1);
    }
    return result;
}

static ex
adjugate_cell(const matrix &m, unsigned row, unsigned col)
{
    return (row + col) % 2 == 0 ?
        minor_matrix(m, col, row).determinant() :
        -minor_matrix(m, col, row).determinant();
}

static symvector
feynman_x(int ndens)
{
    return symbolsequence("x", ndens);
}

static pair<ex, ex>
feynman_uf(const ex &denominators, const ex &loopmom, const ex &sprules, const symvector &X)
{
    ex dens = denominators.expand().subs(sprules, subs_options::algebraic);
    unsigned N = dens.nops();
    unsigned L = loopmom.nops();
    matrix A(L, L);
    matrix B(L, 1);
    ex C;
    if (denominators.nops() != X.size()) {
        throw PolyexpError("internal Feynman parameter count mismatch");
    }
    for (unsigned d = 0; d < N; d++) {
        ex D = dens.op(d).expand();
        matrix a(L, L);
        matrix b(L, 1);
        bool has_a = false;
        bool has_b = false;
        for (unsigned i = 0; i < L; i++) {
            a(i, i) = D.coeff(loopmom.op(i), 2);
            has_a = has_a || (!a(i, i).is_zero());
            D -= a(i, i)*loopmom.op(i)*loopmom.op(i);
            ex ki = D.coeff(loopmom.op(i), 1);
            for (unsigned j = i + 1; j < L; j++) {
                ex k = ki.coeff(loopmom.op(j), 1);
                a(i, j) = a(j, i) = k/2;
                has_a = has_a || (!k.is_zero());
                D -= k*loopmom.op(i)*loopmom.op(j);
            }
            b(i, 0) = D.coeff(loopmom.op(i), 1);
            has_b = has_b || (!b(i, 0).is_zero());
            D -= (b(i, 0)*loopmom.op(i)).expand();
        }
        A = A.add(a.mul_scalar(X[d]));
        B = B.add(b.mul_scalar(X[d]/2));
        C += X[d]*D;
        if (!has_a && !has_b) {
            ostringstream message;
            message << "denominator #" << d + 1 << " is free of the loop momenta";
            throw PolyexpError(message.str());
        }
    }
    ex U = A.determinant().expand();
    ex F = C*U;
    for (unsigned i = 0; i < L; i++)
    for (unsigned j = 0; j < L; j++) {
        ex k = (B(i, 0)*B(j, 0)).expand().subs(sprules, subs_options::algebraic);
        if (!k.is_zero()) {
            F -= adjugate_cell(A, i, j)*k;
        }
    }
    return make_pair(U, F.expand());
}

template <typename F> static void
term_iter(const ex &e, F yield)
{
    if (is_a<add>(e)) {
        for (const auto &t : e) {
            yield(t);
        }
    } else {
        yield(e);
    }
}

template <typename F> static void
factor_iter(const ex &e, F yield)
{
    if (is_a<mul>(e)) {
        for (const auto &f : e) {
            if (is_a<power>(f)) {
                if (!is_a<numeric>(f.op(1))) {
                    throw PolyexpError("non-numeric power in polynomial");
                }
                yield(f.op(0), ex_to<numeric>(f.op(1)).to_int());
            } else {
                yield(f, 1);
            }
        }
    } else if (is_a<power>(e)) {
        if (!is_a<numeric>(e.op(1))) {
            throw PolyexpError("non-numeric power in polynomial");
        }
        yield(e.op(0), ex_to<numeric>(e.op(1)).to_int());
    } else {
        yield(e, 1);
    }
}

static void
collect_symbols(const ex &e, set<ex, ex_is_less> &symbols)
{
    if (is_a<symbol>(e)) {
        symbols.insert(e);
    }
    for (size_t i = 0; i < e.nops(); i++) {
        collect_symbols(e.op(i), symbols);
    }
}

static string
symbol_name(const ex &s)
{
    ostringstream out;
    out << s;
    return out.str();
}

static void
validate_known_symbols(const ex &poly, const symvector &vars)
{
    set<ex, ex_is_less> allowed;
    for (const auto &v : vars) {
        allowed.insert(v);
    }
    set<ex, ex_is_less> found;
    collect_symbols(poly, found);
    for (const auto &s : found) {
        if (allowed.find(s) == allowed.end()) {
            throw PolyexpError("G contains unknown symbol " + symbol_name(s));
        }
    }
}

static bool
has_any_var(const ex &e, const symvector &vars)
{
    for (const auto &v : vars) {
        if (e.has(v)) {
            return true;
        }
    }
    return false;
}

static map<vector<long>, ex>
coefficient_rules(const ex &poly, const symvector &vars)
{
    map<ex, size_t, ex_is_less> var2idx;
    for (size_t i = 0; i < vars.size(); i++) {
        var2idx[vars[i]] = i;
    }
    map<vector<long>, ex> result;
    term_iter(poly.expand(), [&](const ex &term) {
        vector<long> exponents(vars.size(), 0);
        exvector coef;
        factor_iter(term, [&](const ex &factor, int power) {
            auto it = var2idx.find(factor);
            if (it != var2idx.end()) {
                exponents[it->second] += power;
                return;
            }
            if (has_any_var(factor, vars)) {
                throw PolyexpError("G is not polynomial in the expansion variables");
            }
            if (power == 1) {
                coef.push_back(factor);
            } else {
                coef.push_back(pow(factor, power));
            }
        });
        ex coefficient = 1;
        for (const auto &c : coef) {
            coefficient *= c;
        }
        result[exponents] += coefficient.normal();
    });
    for (auto it = result.begin(); it != result.end();) {
        if (it->second.normal().is_zero()) {
            it = result.erase(it);
        } else {
            ++it;
        }
    }
    return result;
}

static vector<long>
normalize_laurent_rules(map<vector<long>, ex> &rules)
{
    vector<long> shift;
    if (rules.empty()) {
        return shift;
    }
    shift.assign(rules.begin()->first.size(), 0);
    bool first = true;
    for (const auto &rule : rules) {
        if (first) {
            shift = rule.first;
            first = false;
            continue;
        }
        for (size_t i = 0; i < shift.size(); i++) {
            shift[i] = min(shift[i], rule.first[i]);
        }
    }
    bool needs_shift = false;
    for (long value : shift) {
        needs_shift = needs_shift || value < 0;
    }
    if (!needs_shift) {
        fill(shift.begin(), shift.end(), 0);
        return shift;
    }

    map<vector<long>, ex> normalized;
    for (const auto &rule : rules) {
        vector<long> exponents = rule.first;
        for (size_t i = 0; i < exponents.size(); i++) {
            exponents[i] -= shift[i];
        }
        normalized[exponents] += rule.second;
    }
    rules.swap(normalized);
    return shift;
}

static matrix
rref(matrix m)
{
    unsigned rows = m.rows();
    unsigned cols = m.cols();
    unsigned lead = 0;
    for (unsigned r = 0; r < rows && lead < cols; r++) {
        unsigned pivot = r;
        while (pivot < rows && m(pivot, lead).normal().is_zero()) {
            pivot++;
        }
        if (pivot == rows) {
            lead++;
            r--;
            continue;
        }
        if (pivot != r) {
            for (unsigned c = 0; c < cols; c++) {
                ex tmp = m(r, c);
                m(r, c) = m(pivot, c);
                m(pivot, c) = tmp;
            }
        }
        ex div = m(r, lead);
        for (unsigned c = 0; c < cols; c++) {
            m(r, c) = (m(r, c)/div).normal();
        }
        for (unsigned i = 0; i < rows; i++) {
            if (i == r) {
                continue;
            }
            ex factor = m(i, lead);
            if (!factor.normal().is_zero()) {
                for (unsigned c = 0; c < cols; c++) {
                    m(i, c) = (m(i, c) - factor*m(r, c)).normal();
                }
            }
        }
        lead++;
    }
    return m;
}

static vector<vector<ex>>
nonzero_rows(const matrix &m)
{
    vector<vector<ex>> rows;
    for (unsigned r = 0; r < m.rows(); r++) {
        bool any = false;
        vector<ex> row;
        for (unsigned c = 0; c < m.cols(); c++) {
            ex value = m(r, c).normal();
            any = any || !value.is_zero();
            row.push_back(value);
        }
        if (any) {
            rows.push_back(row);
        }
    }
    return rows;
}

static vector<vector<ex>>
nullspace_rows(const vector<vector<long>> &points)
{
    if (points.size() <= 1) {
        return {};
    }
    unsigned rows = points.size() - 1;
    unsigned cols = points[0].size();
    matrix diff(rows, cols);
    for (unsigned r = 0; r < rows; r++)
    for (unsigned c = 0; c < cols; c++) {
        diff(r, c) = points[r + 1][c] - points[r][c];
    }
    matrix rr = rref(diff);
    vector<int> pivot_col;
    vector<bool> pivot(cols, false);
    for (unsigned r = 0; r < rr.rows(); r++) {
        for (unsigned c = 0; c < cols; c++) {
            if (!rr(r, c).normal().is_zero()) {
                pivot_col.push_back(c);
                pivot[c] = true;
                break;
            }
        }
    }
    unsigned dim = cols - pivot_col.size();
    if (dim == 0) {
        return {};
    }
    matrix basis(dim, cols);
    unsigned row = 0;
    for (unsigned free_col = 0; free_col < cols; free_col++) {
        if (pivot[free_col]) {
            continue;
        }
        for (unsigned c = 0; c < cols; c++) {
            basis(row, c) = 0;
        }
        basis(row, free_col) = 1;
        for (size_t p = 0; p < pivot_col.size(); p++) {
            basis(row, pivot_col[p]) = -rr(p, free_col);
        }
        row++;
    }
    return nonzero_rows(rref(basis));
}

static unsigned
matrix_rank(matrix m)
{
    matrix rr = rref(m);
    unsigned rank = 0;
    for (unsigned r = 0; r < rr.rows(); r++) {
        bool any = false;
        for (unsigned c = 0; c < rr.cols(); c++) {
            any = any || !rr(r, c).normal().is_zero();
        }
        if (any) {
            rank++;
        }
    }
    return rank;
}

static unsigned
point_rank(const vector<vector<long>> &points)
{
    if (points.size() <= 1) {
        return 0;
    }
    unsigned rows = points.size() - 1;
    unsigned cols = points[0].size();
    matrix diff(rows, cols);
    for (unsigned r = 0; r < rows; r++)
    for (unsigned c = 0; c < cols; c++) {
        diff(r, c) = points[r + 1][c] - points[0][c];
    }
    return matrix_rank(diff);
}

static vector<vector<long>>
normaliz_normals(const vector<vector<long>> &points)
{
    if (points.empty()) {
        return {};
    }
    try {
        libnormaliz::Cone<long> cone(libnormaliz::InputType::polytope, points);
        cone.compute({libnormaliz::ConeProperty::SupportHyperplanes});
        return cone.getSupportHyperplanes();
    } catch (const exception &e) {
        throw PolyexpError(string("Normaliz failed: ") + e.what());
    } catch (...) {
        throw PolyexpError("Normaliz failed");
    }
}

static bool
ex_less(const ex &a, const ex &b)
{
    ex diff = (a - b).normal();
    if (diff.is_zero()) {
        return false;
    }
    if (!is_a<numeric>(diff)) {
        return ex_is_less()(a, b);
    }
    return ex_to<numeric>(diff).is_negative();
}

static bool
region_less(const vector<ex> &a, const vector<ex> &b)
{
    for (size_t i = 0; i < a.size() && i < b.size(); i++) {
        if ((a[i] - b[i]).normal().is_zero()) {
            continue;
        }
        return ex_less(a[i], b[i]);
    }
    return a.size() < b.size();
}

static vector<vector<ex>>
regions_from_points(const vector<vector<long>> &points)
{
    vector<vector<ex>> normals = nullspace_rows(points);
    vector<vector<ex>> regions;
    if (!normals.empty()) {
        for (const auto &normal : normals) {
            if (normal.empty() || normal[0].normal().is_zero()) {
                continue;
            }
            regions.push_back(vector<ex>(normal.begin() + 1, normal.end()));
        }
    } else {
        size_t dim = points[0].size();
        for (const auto &hyperplane : normaliz_normals(points)) {
            if (hyperplane.size() != dim && hyperplane.size() != dim + 1) {
                throw PolyexpError("Normaliz returned a hyperplane with unexpected dimension");
            }
            const vector<long> normal(hyperplane.begin(), hyperplane.begin() + dim);
            if (normal.empty() || normal[0] <= 0) {
                continue;
            }
            vector<ex> region;
            for (size_t i = 1; i < normal.size(); i++) {
                region.push_back(ex(normal[i])/normal[0]);
            }
            regions.push_back(region);
        }
    }
    sort(regions.begin(), regions.end(), region_less);
    regions.erase(unique(regions.begin(), regions.end(), [](const vector<ex> &a, const vector<ex> &b) {
        if (a.size() != b.size()) {
            return false;
        }
        for (size_t i = 0; i < a.size(); i++) {
            if (!(a[i] - b[i]).normal().is_zero()) {
                return false;
            }
        }
        return true;
    }), regions.end());
    return regions;
}

static bool
solve_linear_system(const vector<vector<ex>> &A, const vector<ex> &b, vector<ex> &solution)
{
    if (A.empty()) {
        return false;
    }
    unsigned rows = A.size();
    unsigned vars = A[0].size();
    matrix aug(rows, vars + 1);
    for (unsigned r = 0; r < rows; r++) {
        for (unsigned c = 0; c < vars; c++) {
            aug(r, c) = A[r][c];
        }
        aug(r, vars) = b[r];
    }
    matrix rr = rref(aug);
    solution.assign(vars, 0);
    for (unsigned r = 0; r < rr.rows(); r++) {
        int pivot = -1;
        for (unsigned c = 0; c < vars; c++) {
            if (!rr(r, c).normal().is_zero()) {
                pivot = c;
                break;
            }
        }
        if (pivot < 0) {
            if (!rr(r, vars).normal().is_zero()) {
                return false;
            }
            continue;
        }
        solution[pivot] = rr(r, vars).normal();
    }
    return true;
}

static vector<size_t>
facet_indices(const vector<vector<long>> &points, const vector<long> &hyperplane)
{
    size_t dim = points[0].size();
    vector<size_t> result;
    for (size_t i = 0; i < points.size(); i++) {
        long value = 0;
        if (hyperplane.size() == dim + 1) {
            value = hyperplane[dim];
        }
        for (size_t j = 0; j < dim; j++) {
            value += hyperplane[j]*points[i][j];
        }
        if (value == 0) {
            result.push_back(i);
        }
    }
    return result;
}

static bool
asy_normal_for_facet(
    const vector<vector<long>> &points,
    const vector<size_t> &facet,
    size_t nparams,
    vector<ex> &region)
{
    if (facet.empty()) {
        return false;
    }
    size_t vars = nparams; // v1..v(n-1), plus the common facet level.
    vector<vector<ex>> A;
    vector<ex> b;
    for (size_t idx : facet) {
        const vector<long> &p = points[idx];
        vector<ex> row(vars, 0);
        for (size_t k = 0; k + 1 < nparams; k++) {
            row[k] = p[k + 2];
        }
        row[nparams - 1] = -1;
        A.push_back(row);
        b.push_back(-p[0]);
    }

    vector<ex> solution;
    if (!solve_linear_system(A, b, solution)) {
        return false;
    }

    ex level = solution[nparams - 1];
    for (const auto &p : points) {
        ex value = p[0] - level;
        for (size_t k = 0; k + 1 < nparams; k++) {
            value += solution[k]*p[k + 2];
        }
        value = value.normal();
        if (is_a<numeric>(value) && ex_to<numeric>(value).is_negative()) {
            return false;
        }
        if (!is_a<numeric>(value)) {
            return false;
        }
    }

    region.clear();
    region.push_back(0);
    for (size_t k = 0; k + 1 < nparams; k++) {
        region.push_back(solution[k].normal());
    }
    return true;
}

static vector<vector<ex>>
asy_regions_from_points(const vector<vector<long>> &points, size_t nparams)
{
    if (points.empty() || nparams == 0) {
        return {};
    }
    unsigned integralDim = nparams - 1;
    unsigned rank = point_rank(points);
    if (rank == 0) {
        return {};
    }
    if (integralDim != rank - 1) {
        return {};
    }

    vector<vector<long>> projected;
    for (const auto &point : points) {
        if (point.size() != nparams + 1) {
            throw PolyexpError("unexpected Asy point dimension");
        }
        projected.emplace_back(point.begin(), point.end() - 1);
    }
    if (point_rank(projected) != rank) {
        return {};
    }

    vector<vector<ex>> regions;
    for (const auto &hyperplane : normaliz_normals(projected)) {
        if (hyperplane.size() != projected[0].size() && hyperplane.size() != projected[0].size() + 1) {
            throw PolyexpError("Normaliz returned a projected hyperplane with unexpected dimension");
        }
        vector<size_t> facet = facet_indices(projected, hyperplane);
        vector<ex> region;
        if (asy_normal_for_facet(points, facet, nparams, region)) {
            regions.push_back(region);
        }
    }

    sort(regions.begin(), regions.end(), region_less);
    regions.erase(unique(regions.begin(), regions.end(), [](const vector<ex> &a, const vector<ex> &b) {
        if (a.size() != b.size()) {
            return false;
        }
        for (size_t i = 0; i < a.size(); i++) {
            if (!(a[i] - b[i]).normal().is_zero()) {
                return false;
            }
        }
        return true;
    }), regions.end());
    return regions;
}

static void
print_regions(const vector<vector<ex>> &regions)
{
    cout << "{";
    for (size_t i = 0; i < regions.size(); i++) {
        if (i != 0) {
            cout << ", ";
        }
        cout << "{";
        for (size_t j = 0; j < regions[i].size(); j++) {
            if (j != 0) {
                cout << ", ";
            }
            cout << regions[i][j];
        }
        cout << "}";
    }
    cout << "}" << endl;
}

static string
json_escape(const string &value)
{
    ostringstream out;
    for (char c : value) {
        switch (c) {
        case '"':
            out << "\\\"";
            break;
        case '\\':
            out << "\\\\";
            break;
        case '\b':
            out << "\\b";
            break;
        case '\f':
            out << "\\f";
            break;
        case '\n':
            out << "\\n";
            break;
        case '\r':
            out << "\\r";
            break;
        case '\t':
            out << "\\t";
            break;
        default:
            out << c;
            break;
        }
    }
    return out.str();
}

static void
print_json_region_entry(const ex &entry)
{
    ex value = entry.normal();
    if (!is_a<numeric>(value)) {
        throw PolyexpError("region entry is not rational");
    }
    numeric n = ex_to<numeric>(value);
    if (!n.is_rational()) {
        throw PolyexpError("region entry is not rational");
    }
    if (n.is_integer()) {
        cout << n;
        return;
    }
    ostringstream rendered;
    rendered << n;
    cout << "\"" << json_escape(rendered.str()) << "\"";
}

static void
print_json_regions(const vector<vector<ex>> &regions)
{
    cout << "[";
    for (size_t i = 0; i < regions.size(); i++) {
        if (i != 0) {
            cout << ",";
        }
        cout << "[";
        for (size_t j = 0; j < regions[i].size(); j++) {
            if (j != 0) {
                cout << ",";
            }
            print_json_region_entry(regions[i][j]);
        }
        cout << "]";
    }
    cout << "]" << endl;
}

static void
print_variables(const symvector &vars)
{
    cout << "{";
    for (size_t i = 0; i < vars.size(); i++) {
        if (i != 0) {
            cout << ", ";
        }
        cout << vars[i];
    }
    cout << "}";
}

static void
print_points(const vector<vector<long>> &points)
{
  // cout << "{";
  cout << endl;
  for (size_t i = 0; i < points.size(); i++) {
    // if (i != 0) {
    //     cout << ", ";
    // }
    cout << "\t{";
    for (size_t j = 0; j < points[i].size(); j++) {
      if (j != 0) {
	cout << ", ";
      }
      cout << points[i][j];
    }
    cout << "}\n";
  }
  // cout << "}";
}

static int
run(const char *specfile, bool quiet, bool useAsy, bool json)
{
    parser reader;
    ex input = readfile(specfile, reader);
    if (input.nops() != 4) {
        throw PolyexpError("input must be {propagators, loopMomenta, invariantRules, smallSymbol}");
    }
    ex denominators = input.op(0);
    ex loopmomenta = input.op(1);
    ex productrules = normalize_productrules(input.op(2));
    ex small = input.op(3);
    if (!is_a<symbol>(small)) {
        throw PolyexpError("small expansion parameter must be a symbol");
    }

    symvector x = feynman_x(denominators.nops());
    pair<ex, ex> uf = feynman_uf(denominators, loopmomenta, productrules, x);
    ex G = (useAsy ? uf.first*uf.second : uf.first + uf.second).expand();

    symvector pvs;
    pvs.push_back(ex_to<symbol>(small));
    pvs.insert(pvs.end(), x.begin(), x.end());
    validate_known_symbols(G, pvs);
    map<vector<long>, ex> rules = coefficient_rules(G, pvs);
    vector<long> laurent_shift = normalize_laurent_rules(rules);

    vector<vector<long>> points;
    for (const auto &rule : rules) {
        points.push_back(rule.first);
    }
    vector<vector<ex>> regions = useAsy ? asy_regions_from_points(points, x.size()) : regions_from_points(points);
    if (!quiet && !json) {
        cout << "Polynomial mode: " << (useAsy ? "Asy U*F" : "U+F") << "\n";
        cout << "Feynman parameters: ";
        print_variables(x);
        cout << "\nU: " << uf.first
             << "\nF: " << uf.second
             << "\nG: " << G;
        bool shifted = false;
        for (long value : laurent_shift) {
            shifted = shifted || value != 0;
        }
        if (shifted) {
            cout << "\nLaurent exponent shift: {";
            for (size_t i = 0; i < laurent_shift.size(); i++) {
                if (i != 0) {
                    cout << ", ";
                }
                cout << laurent_shift[i];
            }
            cout << "}";
        }
        cout
             << "\nNewton polytope points: ";
        print_points(points);
        cout << "\nRegions: ";
    }
    if (json) {
        print_json_regions(regions);
    } else {
        print_regions(regions);
    }
    return 0;
}

int
main(int argc, char **argv)
{
    bool quiet = false;
    bool useAsy = false;
    bool json = false;
    const char *specfile = nullptr;
    for (int i = 1; i < argc; i++) {
        string arg = argv[i];
        if (arg == "-q") {
            quiet = true;
        } else if (arg == "--asy") {
            useAsy = true;
        } else if (arg == "--json") {
            json = true;
        } else if (specfile == nullptr) {
            specfile = argv[i];
        } else {
            cerr << "usage: polyexp [-q] [--asy] [--json] spec-file" << endl;
            return 2;
        }
    }
    if (specfile == nullptr) {
        cerr << "usage: polyexp [-q] [--asy] [--json] spec-file" << endl;
        return 2;
    }
    try {
        return run(specfile, quiet, useAsy, json);
    } catch (const exception &e) {
        cerr << "polyexp: " << e.what() << endl;
        return 1;
    }
}
