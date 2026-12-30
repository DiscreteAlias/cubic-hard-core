// Export the untrusted, unmerged transition table without compiler metadata.
#include "walks.hpp"
#include <string>
int main(int argc, char** argv){
    assert(argc==1 || (argc==2 && std::string(argv[1])=="--turns"));
    words(argc==1 ? 8 : 10,true);
    complete_automaton();
    for (auto r : trie) {
        for (int a:r) std::cout << a << ' ';
        std::cout << '\n';
    }
}
