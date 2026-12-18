"""Exercise the exact production dispatch block with an eager recording executor.
No builder/index simulation: tests range scheduling only; CLI test covers real checker.
Usage: python3 scheduling_regression.py REPO OUTPUT_DIR [--expect-pass]
"""
import json,subprocess,sys
from pathlib import Path
repo=Path(sys.argv[1]);out=Path(sys.argv[2]);out.mkdir(parents=True,exist_ok=True)
s=(repo/'include/builders/meta_differential_builder.hpp').read_text();start=s.index('        kmeans::thread_pool threads(m_build_config.num_threads);',s.index('    void check(index const& idx)'))
block=s[start:s.index('        threads.wait();',start)+len('        threads.wait();')]
source=r'''
#include <algorithm>
#include <cstdint>
#include <functional>
#include <iostream>
#include <stdexcept>
#include <vector>
namespace kmeans {
struct thread_pool {
 explicit thread_pool(uint64_t) {}
 template<class F> void enqueue(F f) { f(); }
 void wait() {}
};
}
struct k2u {uint64_t n; uint64_t num_contigs() const{return n;}};
int main() {
 unsigned failures=0,cases=0;
 for(uint64_t t:{1,2,4,64}) {
  for(uint64_t n:std::vector<uint64_t>{0,1,2,3,t,1024*t-1,1024*t,1024*t+1,2048*t-1,2048*t,2048*t+1}) {
   ++cases;
   struct {uint64_t num_threads;} m_build_config{t};
   struct {k2u m_k2u;} idx{{n}};
   std::vector<unsigned> visits(n,0);
   unsigned tasks=0; bool passed=true;
   auto exe=[&](uint64_t first,uint64_t last) {
    if(first>=last || last>n) throw std::runtime_error("invalid/empty task range");
    if(++tasks>n) throw std::runtime_error("too many tasks");
    for(auto i=first;i<last;++i) ++visits[i];
   };
   try {
''' + block + r'''
    for(auto count:visits) if(count!=1) throw std::runtime_error("coverage not exactly once");
   } catch (std::exception const& e) {passed=false;std::cerr<<n<<","<<t<<":"<<e.what()<<"\n";}
   if(!passed) ++failures;
  }
 }
 std::cout<<"{\"cases\":"<<cases<<",\"failures\":"<<failures<<"}\n";
 return failures?1:0;
}
'''
(out/'dispatch.cpp').write_text(source)
results=[]
for mode,flags in [('release',['-O2','-DNDEBUG']),('debug',['-O0','-g','-D_GLIBCXX_DEBUG'])]:
 cmd=['g++','-std=c++17',*flags,str(out/'dispatch.cpp'),'-o',str(out/mode)]
 subprocess.run(cmd,check=True,capture_output=True)
 r=subprocess.run([str((out/mode).resolve())],capture_output=True,text=True,timeout=10)
 (out/f'{mode}.log').write_text(r.stdout+r.stderr);results.append({'mode':mode,'returncode':r.returncode,**json.loads(r.stdout)})
(out/'results.json').write_text(json.dumps(results,indent=2));print(json.dumps(results,indent=2))
if any(r['returncode'] for r in results):sys.exit(1)
