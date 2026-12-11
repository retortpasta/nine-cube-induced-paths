// Enumerate the restrictions of an induced path to a five-dimensional face.
// Each output row records 32 local features, in the order given in README.md.
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <iostream>
#include <set>
#include <vector>

using Mask = std::uint32_t;
using Profile = std::array<int, 32>;
constexpr int side = 32;
int LUT[6][6][6];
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

constexpr std::array<int, 6> inverse_multiplicity{0, 3, 6, 14, 42, 210};

void count_long_segments_and_marks(Mask mask, const std::array<int, 32>& path,
                                   int length, Profile& counts) {
    for (int start = 0; start < length; ++start) {
        for (int step : {-1, 1}) {
            unsigned axes = 0;
            for (int t = 1; t <= 5; ++t) {
                int end = start + step * t;
                if (end < 0 || end >= length) break;
                axes |= path[end] ^ path[end - step];
                if (t >= 4) {
                    if (step == 1)
                        counts[14 + t - 4] += inverse_multiplicity[std::popcount(axes)];
                    continue;
                }
                // For t=1,2,3 the first feature for a marked vertex at distance
                // 2 is column 16,19,21 respectively. Further distances follow.
                constexpr std::array<int, 4> first_mark_column{0, 16, 19, 21};
                for (Mask marks = mask; marks; marks &= marks - 1) {
                    unsigned displacement = std::countr_zero(marks) ^ path[start];
                    int distance = std::popcount(displacement);
                    if (distance < 2 || t + distance > 5) continue;
                    int index = first_mark_column[t] + distance - 2;
                    counts[index] += inverse_multiplicity[std::popcount(axes | displacement)];
                }
            }
        }
    }
}

bool summarize(Mask mask, Profile& counts) {
    Mask unseen = mask;
    for (Mask rest = mask; rest; rest &= rest - 1) {
        int start = std::countr_zero(rest);
        if (!(unseen & bit(start)) || std::popcount(mask & adjacency[start]) > 1)
            continue;
        int length = 0, vertex = start;
        std::array<int, 32> path{};
        while (true) {
            path[length++] = vertex;
            unseen &= ~bit(vertex);
            Mask next = adjacency[vertex] & unseen;
            if (!next) break;
            vertex = std::countr_zero(next);
        }
        for (int t = 0; t < 4; ++t) counts[t] += std::max(0, length - t);
        count_long_segments_and_marks(mask, path, length, counts);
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
    // Each triple is selected in increasing vertex order.
    for (Mask first = mask; first; first &= first - 1) {
        int a = std::countr_zero(first);
        for (Mask second = first & (first - 1); second; second &= second - 1) {
            int b = std::countr_zero(second);
            for (Mask third = second & (second - 1); third; third &= third - 1) {
                int c = std::countr_zero(third);
                std::array<int, 3> dists{std::popcount(unsigned(a ^ b)),
                                         std::popcount(unsigned(b ^ c)),
                                         std::popcount(unsigned(c ^ a))};
                std::sort(dists.begin(), dists.end());
                ++counts[LUT[dists[0]][dists[1]][dists[2]]];
            }
        }
    }
    return true;
}

int main() {
    prepare_cube();
    constexpr std::array<std::array<int, 3>, 10> triangles{{
        {1,1,2}, {1,2,3}, {1,3,4}, {1,4,5}, {2,2,2},
        {2,2,4}, {2,3,3}, {2,3,5}, {2,4,4}, {3,3,4}
    }};
    for (std::size_t i = 0; i < triangles.size(); ++i) {
        auto [a, b, c] = triangles[i];
        LUT[a][b][c] = 22 + i;
    }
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
