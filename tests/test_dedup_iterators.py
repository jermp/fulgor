"""Run actual deduplication loop with checked STL iterators and independent group oracle."""
import json,subprocess,sys
from pathlib import Path
repo=Path(sys.argv[1]);out=Path(sys.argv[2]);out.mkdir(parents=True,exist_ok=True)
s=(repo/'tools/pseudoalign.cpp').read_text();start=s.index('    auto curr = queries.begin();');end=s.index('    std::cerr << "number of identical lists',start);block=s[start:end]
source='''#include <algorithm>
#include <cstdint>
#include <iostream>
#include <vector>
using std::size_t;
int main(int argc,char** argv) {
 int n=std::stoi(argv[1]);
 std::vector<std::vector<uint32_t>> queries;
 for(int i=0;i<n;++i) queries.push_back({(uint32_t)i,7,9});
'''+block+'''
 if(queries[0]!=std::vector<uint32_t>({0,7,9})) return 2;
 for(int i=1;i<n;++i) if(queries[i]!=std::vector<uint32_t>({(uint32_t)i})) return 3;
 if(identical_lists!=static_cast<size_t>(n-1)) return 4;
 return 0;
}
'''
(out/'iterators.cpp').write_text(source)
subprocess.run(['g++','-std=c++17','-O0','-g','-D_GLIBCXX_DEBUG',str(out/'iterators.cpp'),'-o',str(out/'test')],check=True,capture_output=True)
import resource
def limit():resource.setrlimit(resource.RLIMIT_CORE,(0,0))
results=[]
for n in [1,2,3,10]:
 r=subprocess.run([str((out/'test').resolve()),str(n)],capture_output=True,text=True,preexec_fn=limit,timeout=5);(out/f'{n}.log').write_text(r.stdout+r.stderr);results.append({'n':n,'returncode':r.returncode})
(out/'results.json').write_text(json.dumps(results,indent=2));print(json.dumps(results,indent=2))
if any(r['returncode'] for r in results):sys.exit(1)
