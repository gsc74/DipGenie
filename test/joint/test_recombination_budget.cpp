#include "../../src/RecombinationBudget.hpp"
#include <cassert>
#include <fstream>
#include <iostream>
using namespace hic::recombination;
int main() {
    const auto human=load("");
    assert(human.size()==23&&human.at("chr1")==1.12&&human.at("chrX")==1.21&&!human.count("chrY"));
    // Paper settings: CHM13 chr1, 101 retained paths, Ne 9809 -> R = 2140 (scripts/compute_R.py).
    for(const char*name:{"chr1","CHM13#0#chr1","1"}) {
        const auto b=compute(human,name,248387328,101,9809);
        assert(b.R==2140&&b.key.find('1')!=std::string::npos);
    }
    assert(compute(human,"CHM13#0#chrY",62460029,101,9809).R==0);
    assert(compute(human,"chrX",154259566,101,9809).R>0);
    bool threw=false;try{compute(human,"CHM13#0#0",4920303,101,9809);}catch(const std::runtime_error&){threw=true;}
    assert(threw);
    const auto mhc=load("test/MHC_recomb_rate.tsv");
    const auto b=compute(mhc,"CHM13#0#0",4920303,101,9809);
    assert(b.key=="CHM13#0#0"&&b.rate==0.46&&b.R==18);
    assert(load("test/human_recomb_rate.tsv")==human);
    std::istringstream bad("chr1\t-1\n");threw=false;try{parse(bad,"bad");}catch(const std::runtime_error&){threw=true;}
    assert(threw);
    std::cout<<"PASS: recombination budget table, PanSN lookup, chrY R=0, MHC R="<<b.R<<'\n';
}
