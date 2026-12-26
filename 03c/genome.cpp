// 输入：reads.fa、基因组 .fai、可选 TE.gff。标准输入为 Bowtie 的前四列。
// 逐位置统计正反向命中数及与 TE 重叠的命中数。不把比对个数当成 reads 数。
#include <algorithm>
#include <fstream>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <unordered_map>
#include <vector>
using namespace std;

struct Query {
    size_t length = 0, plus = 0, minus = 0, any = 0, full = 0;
};

int main(int argc, char **argv) {
    ios::sync_with_stdio(false);
    cin.tie(nullptr);
    if (argc != 3 && argc != 4) return 1;

    // 使用本模块输出的一行一序列 FASTA。数字编号从 1 开始。
    ifstream reads(argv[1]), fai(argv[2]);
    vector<Query> queries(1);
    string line, seq, name;
    while (getline(reads, line)) {
        if (line != ">" + to_string(queries.size()) || !getline(reads, seq) || seq.empty())
            throw runtime_error("Invalid reads.fa");
        queries.push_back({seq.size()});
    }
    if (!reads.eof() || queries.size() < 2) return 1;

    // TE 按注释区间的并集处理。GFF 为 1-based 闭区间，Bowtie 左端从 0 开始。
    unordered_map<string, string> mask;
    size_t start, end, size;
    if (argc == 4) {
        while (getline(fai, line)) {
            if (!(istringstream(line) >> name >> size)) return 1;
            mask[name].resize(size, 0);
        }
        if (!fai.eof() || mask.empty()) return 1;
        ifstream te(argv[3]);
        while (getline(te, line)) {
            if (line.empty() || line[0] == '#') continue;
            string source, type;
            if (!(istringstream(line) >> name >> source >> type >> start >> end)) return 1;
            auto &bases = mask.at(name);
            if (start < 1 || start > end || end > bases.size()) return 1;
            fill(bases.begin() + (start-1), bases.begin() + end, 1);
        }
        if (!te.eof()) return 1;
    }

    size_t id, hits = 0;
    char strand;
    while (cin >> id) {
        if (id == 0 || !(cin >> strand >> name >> start)) return 1;
        auto &q = queries.at(id);
        if (strand == '+') ++q.plus;
        else if (strand == '-') ++q.minus;
        else return 1;
        if (!mask.empty()) {
            const auto &bases = mask.at(name);
            if (start + q.length > bases.size()) return 1;
            auto left = bases.begin() + start;
            size_t bp = count(left, left + q.length, 1);
            q.any += bp > 0;
            q.full += bp == q.length;
        }
        if (++hits % 100000000 == 0) cerr << hits << " alignments\n";
    }
    if (!cin.eof()) return 1;
    cout << "id\tgenome_plus\tgenome_minus\tte_any\tte_full\n";
    for (id = 1; id < queries.size(); ++id) {
        auto &q = queries[id];
        cout << id << '\t' << q.plus << '\t' << q.minus << '\t';
        if (mask.empty()) cout << "NA\tNA\n";
        else cout << q.any << '\t' << q.full << '\n';
    }
    cerr << hits << " total alignments\n";
    return cout.flush() ? 0 : 1;
}
