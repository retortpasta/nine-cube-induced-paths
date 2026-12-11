// Independently enumerate five-cube linear forests using the parity bipartition.
// Output profiles use the same ordering as faces.cpp for a bytewise comparison.
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <set>
#include <vector>

using Mask = std::uint32_t;
using Profile = std::array<int, 14>;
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
    return true;
}

int main() {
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
