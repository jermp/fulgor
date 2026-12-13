#include <algorithm>
#include <atomic>
#include <cassert>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <new>
#include <vector>
#include "threshold_result_cache.hpp"
static std::atomic<bool> forbid_heap{false};
void* operator new(std::size_t n) {
    if (forbid_heap.load()) { std::cerr << "unexpected heap allocation\n"; std::abort(); }
    if (void* p = std::malloc(n ? n : 1)) return p;
    throw std::bad_alloc();
}
void operator delete(void* p) noexcept { std::free(p); }
void operator delete(void* p, std::size_t) noexcept { std::free(p); }
void* operator new[](std::size_t n) { return ::operator new(n); }
void operator delete[](void* p) noexcept { std::free(p); }
void operator delete[](void* p, std::size_t) noexcept { std::free(p); }
using namespace fulgor;
struct scored_id { uint64_t item; uint32_t score; };
using ids_t = std::vector<scored_id>;
static uint64_t checks = 0;
#define CHECK(x) do { ++checks; if (!(x)) { std::cerr << "FAIL line " << __LINE__ << ": " #x "\n"; std::abort(); } } while(0)
static void exact(threshold_cache_context& c, void const* owner, ids_t const& ids,
                  uint64_t threshold, std::vector<uint32_t> const& expected,
                  std::vector<uint32_t>& output, bool hit) {
    CHECK(c.prepare(owner, ids, threshold));
    CHECK(c.lookup(output) == hit);
    if (hit) CHECK(output == expected);
    else c.store(expected);
}
int main() {
    int index_a = 1, index_b = 2;
    void const* a = &index_a; void const* b = &index_b;
    ids_t ids{{3, 2}, {3, 5}, {8, 1}}, aggregate{{3, 7}, {8, 1}}, empty;
    ids_t other{{4, 7}, {8, 1}}, third{{5, 7}, {8, 1}}, weight_changed{{3, 8}, {8, 1}};
    std::vector<uint32_t> out; out.reserve(128);
    std::vector<uint32_t> r1{0, 17, 4}, r2{8, 7}, r3{}, all(64), too_big(65);
    for (uint32_t i=0;i<64;++i) all[i]=63-i;
    const auto per = threshold_cache_context::bytes_per_worker();
    const auto maxworkers = (threshold_cache_context::total_budget-sizeof(result_cache_report_mutex))/per;
    CHECK(threshold_cache_context::fits_budget(maxworkers));
    CHECK(!threshold_cache_context::fits_budget(maxworkers+1));
    CHECK(!threshold_cache_context::fits_budget(0));
    CHECK(!threshold_cache_context::fits_budget(UINT64_MAX));
    CHECK(per * maxworkers + sizeof(result_cache_report_mutex) <= threshold_cache_context::total_budget);
    CHECK(threshold_cache_context::mapping_size() % size_t(sysconf(_SC_PAGESIZE)) == 0);
    {
        forbid_heap = true;
        threshold_cache_context c(result_cache_mode::on, a, 1, 2, true);
        CHECK(c.cache && c.mapped_bytes == threshold_cache_context::mapping_size());
        exact(c,a,ids,0,all,out,false); // T0 nonempty all-reference ordered value.
        exact(c,a,aggregate,0,all,out,true); // Duplicate color IDs aggregate exactly.
        CHECK(c.key.size==2 && c.key.pairs[0].weight==7);
        exact(c,a,aggregate,1,r1,out,false); // Threshold is full equality member.
        exact(c,a,aggregate,1,r1,out,true);
        exact(c,a,other,1,r2,out,false); // Same full hash, distinct key: eviction.
        exact(c,a,aggregate,1,r1,out,true); // Hit selects opposite LRU way.
        exact(c,a,third,1,r3,out,false); // Cache an empty result.
        exact(c,a,third,1,r3,out,true);
        CHECK(out.empty());
        exact(c,a,other,1,r2,out,false); // Earlier other key was evicted.
        CHECK(c.evictions==3);
        CHECK(!c.prepare(a,empty,0));
        CHECK(!c.lookup(out)); c.store(r1);
        CHECK(c.empty_bypass==1);
        exact(c,b,other,1,r3,out,false); // Same key, new immutable owner, no reuse.
        CHECK(c.scope_resets==1);
        exact(c,b,other,1,r3,out,true);
        exact(c,a,other,1,r2,out,false); // Returning to old owner also resets.
        CHECK(c.scope_resets==2);
        forbid_heap = false;
    }
    ids_t sixteen, seventeen, unsorted{{8,1},{3,1}}, overflow{{3,UINT32_MAX},{3,2}};
    for(uint32_t i=0;i<17;++i) seventeen.push_back({i,1});
    sixteen.assign(seventeen.begin(),seventeen.begin()+16);
    {
        threshold_cache_context c(result_cache_mode::on,a,1);
        forbid_heap=true;
        exact(c,a,sixteen,15,r1,out,false);
        exact(c,a,sixteen,15,r1,out,true);
        CHECK(!c.prepare(a,seventeen,15)); CHECK(!c.lookup(out)); c.store(r2);
        CHECK(!c.prepare(a,unsorted,15)); CHECK(!c.lookup(out)); c.store(r2);
        CHECK(c.key_bypass==2);
        CHECK(c.prepare(a,ids,1)); CHECK(!c.lookup(out)); c.store(too_big);
        CHECK(c.value_bypass==1);
        CHECK(c.prepare(a,ids,1)); CHECK(!c.lookup(out)); c.store(all);
        exact(c,a,ids,1,all,out,true);
        CHECK(c.prepare(a,overflow,1)); CHECK(c.key.pairs[0].weight==1); // Existing uint32 arithmetic.
        forbid_heap=false;
    }
    {
        threshold_cache_context c(result_cache_mode::on,a,1,2,true);
        forbid_heap=true;
        exact(c,a,ids,UINT64_MAX,r1,out,false);
        exact(c,a,weight_changed,UINT64_MAX,r2,out,false);
        exact(c,a,ids,UINT64_MAX,r1,out,true);
        exact(c,a,weight_changed,UINT64_MAX,r2,out,true);
        exact(c,a,ids,UINT32_MAX,r3,out,false);
        exact(c,a,ids,UINT32_MAX,r3,out,true);
        forbid_heap=false;
    }
    for (auto mode : {result_cache_mode::off,result_cache_mode::keys}) {
        threshold_cache_context c(mode,a,1);
        forbid_heap=true;
        CHECK(!c.cache && c.mapped_bytes==0);
        CHECK(c.prepare(a,ids,1)==(mode==result_cache_mode::keys));
        CHECK(!c.lookup(out)); c.store(all);
        CHECK(c.hits==0 && c.stores==0);
        CHECK(c.prepared==uint64_t(mode==result_cache_mode::keys));
        forbid_heap=false;
    }
    {
        threshold_cache_context c(result_cache_mode::on,a,maxworkers+1);
        CHECK(c.mode==result_cache_mode::off && c.budget_disabled && !c.cache);
        CHECK(!c.prepare(a,ids,1));
    }
    // All contexts coexist at the maximum accepted worker count; independent owner state.
    alignas(threshold_cache_context) unsigned char arena[64*sizeof(threshold_cache_context)];
    CHECK(maxworkers<=64);
    forbid_heap=true;
    size_t total=sizeof(result_cache_report_mutex);
    for (uint64_t i=0;i<maxworkers;++i) {
        auto* c=new(arena+i*sizeof(threshold_cache_context)) threshold_cache_context(result_cache_mode::on,a,maxworkers);
        CHECK(c->cache!=nullptr); total+=c->mapped_bytes+sizeof(*c);
        exact(*c,a,ids,1,r1,out,false);
        if(i%2) c->bind(b);
    }
    CHECK(total <= threshold_cache_context::total_budget);
    for(uint64_t i=0;i<maxworkers;++i) {
        auto* c=reinterpret_cast<threshold_cache_context*>(arena+i*sizeof(threshold_cache_context));
        exact(*c,a,ids,1,r1,out,i%2==0);
        c->~threshold_cache_context();
    }
    forbid_heap=false;
    // Adversarial collision fuzz: reference model is a two-way LRU keyed by full pair data.
    struct model_entry { uint32_t id=0; uint64_t t=0; bool valid=false; } model[2];
    uint32_t victim=0, rng=23;
    ids_t input{{0,1}};
    std::vector<uint32_t> expected(1);
    threshold_cache_context fuzz(result_cache_mode::on,a,1,2,true);
    forbid_heap=true;
    for(uint32_t i=0;i<100000;++i) {
        rng=rng*1664525+1013904223;
        uint32_t id=(rng>>8)%7; uint64_t t=(rng>>20)%3;
        input[0].item=id; expected[0]=id+uint32_t(t)*100;
        CHECK(fuzz.prepare(a,input,t));
        int found=-1;
        for(int j=0;j<2;++j) if(model[j].valid && model[j].id==id && model[j].t==t) found=j;
        bool hit=fuzz.lookup(out); CHECK(hit==(found!=-1));
        if(hit) { CHECK(out==expected); victim=1-found; }
        else {
            fuzz.store(expected);
            uint32_t way=!model[0].valid?0:!model[1].valid?1:victim;
            model[way]={id,t,true}; victim=1-way;
        }
    }
    forbid_heap=false;
    std::cout << "PASS checks=" << checks << " page=" << sysconf(_SC_PAGESIZE)
              << " cache_object=" << sizeof(fixed_result_cache)
              << " mapped=" << threshold_cache_context::mapping_size()
              << " context=" << sizeof(threshold_cache_context)
              << " report_mutex=" << sizeof(result_cache_report_mutex)
              << " max_workers=" << maxworkers << " total_at_max=" << total << '\n';
}
