"""Change just the scratch allocation in the archived positive transfer."""
from pathlib import Path
src=Path('../eight/src/engine.cpp').read_text()
fragment=src[src.index('Mem halves('):src.index('vector<int> ordering;')]
assert fragment.count('Mem a(new double[cap]),b(new double[cap]);')==1
assert fragment.count('a.swap(b);')==3 and fragment.count('return b;')==1
fragment=fragment.replace('Mem halves(','Mem buffered_halves(')
fragment=fragment.replace('Mem a(new double[cap]),b(new double[cap]);',r'''
  char name[]="work/tmp-half.XXXXXX";
  int fd=mkstemp(name);assert(fd>=0);assert(!unlink(name));
  size_t bytes=sizeof(double)*cap;
  assert(!ftruncate(fd,bytes));
  auto scratch=(double*)mmap(nullptr,bytes,PROT_READ|PROT_WRITE,MAP_SHARED,fd,0);
  assert(scratch!=MAP_FAILED&&!close(fd));
  Mem saved(new double[cap]);double *a=saved.get(),*b=scratch;
  ''')
fragment=fragment.replace('a.get()','a').replace('b.get()','b').replace('a.swap(b);','swap(a,b);')
fragment=fragment.replace('return b;','assert(b==saved.get()&&a==scratch);assert(!munmap(scratch,bytes));return saved;')
Path('work/buffered.hpp').write_text(fragment)
