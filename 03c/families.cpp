// 输入 Bowtie 前四列。公共库按“序列、方向、Rfam 家族组合”汇总。
// 本物种位置原样传递。全部原始位置始终保留在 ncrna/hits.tsv.gz。
#include <iostream>
#include <string>
#include <unordered_set>
using namespace std;

int main() {
    ios::sync_with_stdio(false);
    cin.tie(nullptr);
    string line;
    unordered_set<string> seen;
    size_t total = 0;
    while (getline(cin, line)) {
        auto left = line.find('\t');
        if (left == string::npos || line.size() <= left + 3) return 1;
        if (line.compare(left + 3, 5, "RFSEQ") == 0) {
            auto bar = line.find('|', left + 3), end = line.rfind('\t');
            if (bar == string::npos || bar >= end) return 1;
            string key = line.substr(0, left+3) + line.substr(bar+1, end-bar-1);
            if (seen.insert(key).second) cout << key << "\t.\n";
        } else {
            cout << line << '\n';
        }
        if (++total % 100000000 == 0) cerr << total << " alignments\n";
    }
    cerr << total << " total alignments\n";
    return cin.eof() && cout.flush() ? 0 : 1;
}
