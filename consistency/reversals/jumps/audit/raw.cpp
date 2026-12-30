// Export the untrusted, unmerged transition table without compiler metadata.
#include "walks.hpp"
int main(){
    words(8,true);
    complete_automaton();
    for (auto r : trie) {
        for (int a:r) std::cout << a << ' ';
        std::cout << '\n';
    }
}
