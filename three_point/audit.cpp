// Independently enumerate five-cube linear forests using the parity bipartition.
// Output profiles use the same ordering as faces.cpp for a bytewise comparison.
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <iostream>
#include <map>
#include <cstdlib>
#include <string>
#include <tuple>
#include <numeric>
#include <set>
#include <vector>

using Mask = std::uint32_t;
using Profile = std::array<int, 32>;
constexpr Mask bit(int i) { return Mask{1} << i; }

struct Cube {
    std::array<Mask, 32> neighbors{};
    std::array<std::array<Mask, 6>, 32> shells{};
    std::vector<int> even, odd;
    std::array<int, 32> even_index{};

    Cube() {
        for (int vertex = 0; vertex < 32; ++vertex) {
            if (std::popcount(Mask(vertex)) % 2 == 0) {
                even_index[vertex] = int(even.size());
                even.push_back(vertex);
            } else {
                odd.push_back(vertex);
            }
            for (int axis = 0; axis < 5; ++axis)
                neighbors[vertex] |= bit(vertex ^ (1 << axis));
            for (int other = 0; other < 32; ++other)
                shells[vertex][std::popcount(Mask(vertex ^ other))] |= bit(other);
        }
    }
};

using EvenPermutation = std::array<int, 16>;

std::vector<EvenPermutation> automorphisms(const Cube& cube) {
    std::vector<EvenPermutation> result;
    std::array<int, 5> axes = {0, 1, 2, 3, 4};
    do {
        for (int shift : cube.even) {
            EvenPermutation action;
            for (int i = 0; i < 16; ++i) {
                int image = shift;
                for (int j = 0; j < 5; ++j)
                    if (cube.even[i] & bit(j)) image ^= 1 << axes[j];
                action[i] = cube.even_index[image];
            }
            result.push_back(action);
        }
    } while (std::next_permutation(axes.begin(), axes.end()));
    return result;
}

struct Components {
    std::array<int, 32> parent;
    Components() { std::iota(parent.begin(), parent.end(), 0); }
    int root(int vertex) const {
        while (parent[vertex] != vertex) vertex = parent[vertex];
        return vertex;
    }
    bool join(int u, int v) {
        int first = root(u), second = root(v);
        if (first == second) return false;
        parent[first] = second;
        return true;
    }
};

constexpr std::array<int, 6> inverse_face_multiplicity = {0, 3, 6, 14, 42, 210};
constexpr std::array<std::array<int,3>,10> triangle_types = {{
    {1,1,2}, {1,2,3}, {1,3,4}, {1,4,5}, {2,2,2},
    {2,2,4}, {2,3,3}, {2,3,5}, {2,4,4}, {3,3,4}
}};
void count_walks(const Cube& cube, Mask selected, int start, int last, int previous,
                 int length, Mask directions, Profile& row) {
    if(length >= 4 && start < last)
        row[length+10] += inverse_face_multiplicity[std::popcount(directions)];
    if(length > 0 && length <= 3) {
        int col = 16;
        for(int t = 1; t < length; ++t) col += 4 - t;
        for(int d = 2; d <= 5-length; ++d,++col) {
            for(Mask rest=selected & cube.shells[start][d]; rest; rest &= rest-1) {
                int partner = std::countr_zero(rest);
                Mask varied = directions | Mask(start^partner);
                row[col] += inverse_face_multiplicity[std::popcount(varied)];
            }
        }
    }
    if(length == 5) return;
    for(Mask rest = cube.neighbors[last] & selected; rest; rest &= rest-1) {
        int next = std::countr_zero(rest);
        if(next != previous)
          count_walks(cube,selected,start,next,last,length+1,directions|Mask(next^start),row);
    }
}
int triangle_class(int a, int b, int c) {
    std::array<int, 3> d = {std::popcount(Mask(a^b)),std::popcount(Mask(a^c)),std::popcount(Mask(b^c))};
    std::sort(d.begin(),d.end());
    auto iter=std::find(triangle_types.begin(),triangle_types.end(),d);
    if(iter==triangle_types.end()) std::abort();
    return int(iter-triangle_types.begin())+22;
}
bool count_profile(const Cube& cube, Mask even, Mask odd, Profile& row) {
    Mask selected = even | odd;
    std::array<int, 32> degree{};
    for (Mask rest = selected; rest; rest &= rest - 1) {
        int vertex = std::countr_zero(rest);
        degree[vertex] = std::popcount(cube.neighbors[vertex] & selected);
        if (degree[vertex] > 2) return false;
    }
    Components components;
    row[0] = std::popcount(selected);
    for (Mask rest = even; rest; rest &= rest - 1) {
        int u = std::countr_zero(rest);
        for (Mask next = cube.neighbors[u] & odd; next; next &= next - 1) {
            int v = std::countr_zero(next);
            if (!components.join(u, v)) return false;
            ++row[1];
            row[3] += (degree[u] - 1) * (degree[v] - 1);
        }
    }
    for (int vertex = 0; vertex < 32; ++vertex) {
        if (selected & bit(vertex)) {
            if (degree[vertex] == 2) ++row[2];
            for (int distance = 2; distance <= 5; ++distance)
                row[distance + 8] += std::popcount(cube.shells[vertex][distance] & selected);
        } else {
            ++row[4 + std::popcount(selected & cube.neighbors[vertex])];
        }
    }
    static int triangles[32][32][32]{};
    static bool ready = false;
    if(!ready) {
        for(int a=0;a<32;++a) for(int b=a+1;b<32;++b) for(int c=b+1;c<32;++c)
            triangles[a][b][c]=triangle_class(a,b,c);
        ready=true;
    }
    std::vector<int> vertices;
    for(Mask rest=selected;rest;rest&=rest-1) {
        int v = std::countr_zero(rest);
        vertices.push_back(v);
        count_walks(cube,selected,v,v,-1,0,0,row);
    }
    for(unsigned a=0;a<vertices.size();++a) for(unsigned b=a+1;b<vertices.size();++b)
       for(unsigned c=b+1;c<vertices.size();++c) ++row[triangles[vertices[a]][vertices[b]][vertices[c]]];
    return true;
}

struct CoordinatePair {
    Mask coordinates;
    int sign;
};

int sum_pair_products(const std::vector<CoordinatePair>& pairs, Mask used, int remaining) {
    if (remaining == 0) return 1;
    int total = 0;
    for (auto pair : pairs) {
        if ((pair.coordinates & used) == 0)
            total += pair.sign * sum_pair_products(pairs, used | pair.coordinates, remaining - 1);
    }
    return total;
}

std::string triple_variable(int a, int i, int j) {
    std::array<int, 3> sorted = {a, i, j};
    std::sort(sorted.begin(), sorted.end());
    if (!sorted[0]) return "d" + std::to_string(sorted[2]);
    return "t" + std::to_string(sorted[0]) + std::to_string(sorted[1]) + std::to_string(sorted[2]);
}

void enumerate_kernels() {
    using Entry = std::tuple<int, int, int, int, std::string>;
    std::map<Entry, int> entries;
    for (int a = 0; a <= 9; ++a) {
        Mask y = (Mask{1} << a) - 1;
        int capacities[10][10]{};
        Mask representative[10][10]{};
        for (Mask z = 0; z < 512; ++z) {
            int i = std::popcount(z), j = std::popcount(y ^ z);
            ++capacities[i][j];
            representative[i][j] = z;
        }
        for (int i = 0; i <= 9; ++i) {
            for (int j = 0; j <= 9; ++j) {
                if (!capacities[i][j]) continue;
                Mask first = representative[i][j], second = first ^ y;
                std::vector<CoordinatePair> pairs;
                for (int u = 0; u < 9; ++u) {
                    for (int v = u + 1; v < 9; ++v) {
                        int diff_first = bool(first & bit(u)) - bool(first & bit(v));
                        int diff_second = bool(second & bit(u)) - bool(second & bit(v));
                        if (diff_first && diff_second)
                            pairs.push_back({bit(u) | bit(v), diff_first * diff_second});
                    }
                }
                std::string triple = triple_variable(a, i, j);
                std::string distance = "d" + std::to_string(a);
                int max_k = std::min({4, i, j, 9-i, 9-j});
                for (int k = 0; k <= max_k; ++k) {
                    int coefficient = sum_pair_products(pairs, 0, k);
                    entries[{k, 0, i, j, triple}] += coefficient;
                    entries[{k, 1, i, j, triple}] -= coefficient;
                    entries[{k, 1, i, j, distance}] += coefficient * capacities[i][j];
                }
            }
        }
    }
    for (const auto& [entry, coefficient] : entries) {
        if (!coefficient) continue;
        auto [k, complement, i, j, variable] = entry;
        std::cout << k << ' ' << complement << ' ' << i << ' ' << j << ' '
                  << variable << ' ' << coefficient << '\n';
    }
}

int main(int argc, char** argv) {
    if (argc == 2 && std::string(argv[1]) == "--kernels") {
        enumerate_kernels();
        return 0;
    }
    if (argc != 1) return 2;
    Cube cube;
    auto actions = automorphisms(cube);
    std::array<bool, 1u << 16> seen{};
    std::set<Profile> profiles;
    for (Mask index_mask = 0; index_mask < seen.size(); ++index_mask) {
        if (seen[index_mask]) continue;
        for (const auto& action : actions) {
            Mask image = 0;
            for (Mask rest = index_mask; rest; rest &= rest - 1)
                image |= bit(action[std::countr_zero(rest)]);
            seen[image] = true;
        }
        Mask even = 0, eligible_odd = 0;
        for (Mask rest = index_mask; rest; rest &= rest - 1)
            even |= bit(cube.even[std::countr_zero(rest)]);
        for (int v : cube.odd)
            if (std::popcount(cube.neighbors[v] & even) <= 2) eligible_odd |= bit(v);

        // Enumerate every submask, including the empty odd half.
        for (Mask odd = eligible_odd;; odd = (odd - 1) & eligible_odd) {
            Profile row{};
            if (count_profile(cube, even, odd, row)) profiles.insert(row);
            if (odd == 0) break;
        }
    }
    for (const auto& row : profiles) {
        for (int value : row) std::cout << value << ' ';
        std::cout << '\n';
    }
}
