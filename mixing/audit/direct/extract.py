#!/usr/bin/env python3
"""Emit a copy of walks.cpp that also saves the uncompleted trie and class map.

Both files are untrusted inputs to geometry.cpp. The modified compiler runs
inside a temporary directory.
"""

from pathlib import Path
import sys

source = Path(sys.argv[1]).read_text()
edits = (
    ('    complete_automaton();', '''
    {
        std::ofstream out("trie.bin",std::ios::binary);
        out.write((const char*)trie.data(),trie.size()*sizeof(Row));
        out.close();
        assert(out);
    }
    complete_automaton();'''),
    ('    vector<int> last(total,-1);', '''
    {
        std::ofstream out("class.bin",std::ios::binary);
        out.write((const char*)ids.data(),ids.size()*sizeof(int));
        out.close();
        assert(out);
    }
    vector<int> last(total,-1);'''),
)
for old, new in edits:
    if source.count(old) != 1:
        raise ValueError('unexpected generator source')
    source = source.replace(old, new)
print('#include <fstream>')
print(source, end='')
