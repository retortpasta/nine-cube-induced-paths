// Enumerate the restrictions of an induced path to a five-dimensional face.
// Each output row consists of path counts, an exterior degree histogram, ordered
// pair counts at distances 2..5 (see research.md).
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <iostream>
#include <set>
#include <vector>

using Mask = std::uint32_t;
using Profile = std::array<int, 14>;
constexpr int side = 32;
constexpr Mask bit(int vertex) { return Mask{1} << vertex; }

struct Half {
    Mask vertices;
    Mask saturated;
};

std::array<Mask, side> adjacency;
std::array<std::array<Mask, 6>, side> shells;

void prepare_cube() {
    for (int vertex = 0; vertex < side; ++vertex) {
        for (int axis = 0; axis < 5; ++axis)
            adjacency[vertex] |= bit(vertex ^ (1 << axis));
        for (int other = 0; other < side; ++other)
            shells[vertex][std::popcount(unsigned(vertex ^ other))] |= bit(other);
    }
}

std::vector<Half> eligible_halves() {
    std::vector<Half> result;
    for (Mask mask = 0; mask < (1u << 16); ++mask) {
        Mask saturated = 0;
        bool valid = true;
        for (Mask rest = mask; rest; rest &= rest - 1) {
            int vertex = std::countr_zero(rest);
            int degree = std::popcount(mask & adjacency[vertex]);
            if (degree > 2) { valid = false; break; }
            if (degree == 2) saturated |= bit(vertex);
        }
        if (valid) result.push_back({mask, saturated});
    }
    return result;
}

std::vector<Half> orbit_representatives(const std::vector<Half>& halves) {
    std::array<bool, 1u << 16> used{};
    std::vector<Half> result;
    for (auto half : halves) {
        if (used[half.vertices]) continue;
        result.push_back(half);
        std::array<int, 4> perm{0, 1, 2, 3};
        do {
            for (int translate = 0; translate < 16; ++translate) {
                Mask image = 0;
                for (Mask rest = half.vertices; rest; rest &= rest - 1) {
                    int vertex = std::countr_zero(rest), dest = translate;
                    for (int i = 0; i < 4; ++i)
                        if (vertex & (1 << i)) dest ^= 1 << perm[i];
                    image |= bit(dest);
                }
                used[image] = true;
            }
        } while (std::next_permutation(perm.begin(), perm.end()));
    }
    return result;
}

bool summarize(Mask mask, Profile& counts) {
    Mask unseen = mask;
    for (Mask rest = mask; rest; rest &= rest - 1) {
        int start = std::countr_zero(rest);
        if (!(unseen & bit(start)) || std::popcount(mask & adjacency[start]) > 1)
            continue;
        int length = 0, vertex = start;
        while (true) {
            ++length;
            unseen &= ~bit(vertex);
            Mask next = adjacency[vertex] & unseen;
            if (!next) break;
            vertex = std::countr_zero(next);
        }
        for (int t = 0; t < 4; ++t) counts[t] += std::max(0, length - t);
    }
    if (unseen) return false; // Components with degree two everywhere are cycles.
    for (int vertex = 0; vertex < side; ++vertex) {
        if (mask & bit(vertex)) {
            for (int d = 2; d <= 5; ++d)
                counts[10+d-2] += std::popcount(mask & shells[vertex][d]);
        } else {
            counts[4 + std::popcount(mask & adjacency[vertex])]++;
        }
    }
    return true;
}

int main() {
    prepare_cube();
    auto halves = eligible_halves();
    auto reps = orbit_representatives(halves);
    std::set<Profile> profiles;
    for (auto first : reps) {
        for (auto second : halves) {
            if ((first.vertices & second.saturated) || (second.vertices & first.saturated))
                continue;
            Profile row{};
            if (summarize(first.vertices | (second.vertices << 16), row))
                profiles.insert(row);
        }
    }
    for (const auto& row : profiles) {
        for (int value : row) std::cout << value << ' ';
        std::cout << '\n';
    }
}
