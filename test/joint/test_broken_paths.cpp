// Broken haplotype fragments in a GFA are joined by single-base N vertices.
#include "../../src/InputGraph.hpp"
#include <cassert>
#include <filesystem>
#include <fstream>
#include <iostream>
int main() {
    namespace fs=std::filesystem;
    const auto dir=fs::temp_directory_path()/("broken-paths-"+std::to_string(::getpid()));
    fs::create_directories(dir);const auto gfa=dir/"toy.gfa";
    {std::ofstream f(gfa);
     f<<"S\t1\tACGTA\nS\t2\tGG\nS\t3\tTTCAA\nS\t4\tC\n"
      <<"L\t1\t+\t2\t+\t0M\nL\t2\t+\t3\t+\t0M\nL\t1\t+\t4\t+\t0M\nL\t4\t+\t3\t+\t0M\n"
      <<"P\tREF#0#chr\t1+,2+,3+\t*\n"
      <<"P\tA#1#chr#1\t3+\t*\n"              // listed first, but later along the reference
      <<"P\tA#1#chr#0\t1+,4+\t*\n"
      <<"P\tA#2#chr#0\t1+,2+,3+\t*\n";}       // unbroken: name and walk unchanged
    std::map<std::string,std::string> args{{"--gfa",gfa.string()},{"--REF","REF"}};
    auto input=hic::graph_input(args,2);
    assert(input.references.size()==1);
    auto g=input.load(0);
    assert(g.paths.size()==3);
    assert(g.paths[0].name=="REF#0#chr"&&g.spell(0)=="ACGTAGGTTCAA");
    size_t a1=SIZE_MAX,a2=SIZE_MAX;
    for(size_t h=0;h<g.paths.size();++h){if(g.paths[h].name=="A#1#chr")a1=h;if(g.paths[h].name=="A#2#chr#0")a2=h;}
    assert(a1!=SIZE_MAX&&a2!=SIZE_MAX);
    assert(g.spell(a1)=="ACGTACNTTCAA");    // fragment #0, N gap, fragment #1
    assert(g.spell(a2)=="ACGTAGGTTCAA");
    const auto&w=g.paths[a1].walk;
    for(size_t i=1;i<w.size();++i)assert(g.edges.count(hic::NativeGraph::edge(w[i-1],w[i])));
    // Other haplotypes' links are unchanged; the N vertex adds only its own links.
    assert(g.labels.size()==5&&g.labels[4]=="N");
    fs::remove_all(dir);
    std::cout<<"PASS broken GFA haplotype fragments joined by N vertices in reference order; other paths unchanged\n";
}
