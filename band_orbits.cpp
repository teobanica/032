#include <algorithm>
#include <cstdlib>
#include <iostream>
#include <set>
#include <string>
#include <vector>

using Word = std::basic_string<unsigned char>;

// Normalize at the turn with the least cyclic sequence of gap lengths.
// Break ties by the word, with edges named in order of first occurrence.
Word representative(const Word& word) {
    const int size = word.size();
    std::vector<int> turns;
    for (int i = 0; i < size; ++i) {
        if (word[i] == word[(i + size - 1) % size]) turns.push_back(i);
    }
    const int count = turns.size();
    std::vector<int> gaps;
    for (int j = 0; j < count; ++j) {
        gaps.push_back((turns[(j + 1) % count] - turns[j] + size) % size);
    }
    std::vector<int> best_gaps;
    Word best;
    for (int j = 0; j < count; ++j) {
        auto shifted = gaps;
        std::rotate(shifted.begin(), shifted.begin() + j, shifted.end());
        if (!best_gaps.empty() && shifted > best_gaps) continue;
        unsigned char names[256] = {};
        int next = 1;
        Word candidate(size, 0);
        for (int h = 0; h < size; ++h) {
            auto edge = word[(turns[j] + h) % size];
            if (!names[edge]) names[edge] = next++;
            candidate[h] = names[edge] - 1;
        }
        if (best_gaps.empty() || shifted < best_gaps || candidate < best) {
            best_gaps = shifted;
            best = candidate;
        }
    }
    return best;
}

std::set<Word> insert_backtracks(const std::set<Word>& words) {
    std::set<Word> result;
    for (const Word& word : words) {
        std::vector<std::vector<int>> incident(1);
        std::vector<int> parent, visits;
        int vertex = 0;
        for (int edge : word) {
            visits.push_back(vertex);
            if (edge == static_cast<int>(parent.size())) {
                parent.push_back(vertex);
                incident.emplace_back();
                incident[vertex].push_back(edge);
                incident[edge + 1].push_back(edge);
            }
            vertex = parent[edge] + edge + 1 - vertex;
        }
        for (int i = 0; i < static_cast<int>(word.size()); ++i) {
            auto edges = incident[visits[i]];
            edges.push_back(parent.size());  // excursion to a fresh leaf
            for (int edge : edges) {
                Word extended = word;
                extended.insert(i, 2, static_cast<unsigned char>(edge));
                result.insert(representative(extended));
            }
        }
    }
    return result;
}

int main(int argc, char** argv) {
    if (argc != 3) return 1;
    const int r = std::atoi(argv[1]);
    const int extra = std::atoi(argv[2]);
    // Output one word per line using printable ASCII labels starting at '!'.
    if (r < 3 || extra < 0 || r + extra > 90) return 1;
    Word path;
    for (int a = 0; a < r; ++a) path.push_back(a);
    for (int a = r - 1; a >= 0; --a) path.push_back(a);
    std::set<Word> words = {representative(path + path)};
    for (int t = 0; t < extra; ++t) words = insert_backtracks(words);
    for (const Word& word : words) {
        for (auto edge : word) std::cout << static_cast<char>('!' + edge);
        std::cout << '\n';
    }
}
