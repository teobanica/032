#include <array>
#include <cstdint>
#include <iostream>
#include <string>

class Census {
    static constexpr int limit = 32;
    int length, stage, vertices = 1;
    std::array<int, limit> parent{}, route{};
    std::array<unsigned, limit> visits{};
    std::array<std::array<int, limit>, limit> distance{};
    std::uint64_t total = 0, omitted = 0;

    bool is_omitted() const {
        for (int a = 0; a < vertices; ++a) {
            if (__builtin_popcount(visits[a]) < 2) continue;
            for (int b = a + 1; b < vertices; ++b) {
                if (distance[a][b] <= stage || __builtin_popcount(visits[b]) < 2) continue;
                unsigned times = visits[a] | visits[b];
                int last = -1, runs = 0;
                while (times) {
                    int vertex = route[__builtin_ctz(times)];
                    times &= times - 1;
                    if (vertex != last && ++runs == 4) return true;
                    last = vertex;
                }
            }
        }
        return false;
    }

    void visit(int pos, int vertex) {
        if (pos == length) {
            if (vertex == 0) {
                ++total;
                omitted += is_omitted();
            }
            return;
        }
        route[pos] = vertex;
        visits[vertex] |= 1U << pos;
        if (vertex != 0) visit(pos + 1, parent[vertex]);
        if (distance[0][vertex] + 2 <= length - pos) {
            for (int child = vertex + 1; child < vertices; ++child) {
                if (parent[child] == vertex) visit(pos + 1, child);
            }
            // The next unused vertex is the unique canonical name for a new child.
            int child = vertices++;
            parent[child] = vertex;
            for (int j = 0; j < child; ++j) {
                distance[j][child] = distance[child][j] = 1 + distance[vertex][j];
            }
            visit(pos + 1, child);
            --vertices;
        }
        visits[vertex] ^= 1U << pos;
    }

public:
    Census(int k, int s) : length(k), stage(s) {}
    void run() {
        visit(0, 0);
        std::cout << total << " walks " << omitted << " omitted\n";
    }
};

int main(int argc, char** argv) {
    if (argc != 3) return 1;
    int k = std::stoi(argv[1]), s = std::stoi(argv[2]);
    if (k < 2 || k > 32 || k % 2 || s < 2) return 1;
    Census(k, s).run();
}
