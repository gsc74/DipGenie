// --lambda accepts integers, decimals and fractions exactly; malformed values are rejected.
#include "../../src/InferenceTypes.hpp"
#include <cassert>
#include <cstdlib>
#include <iostream>
using namespace hic;
static NormalizedWeights with(const char*lambda) {
    setenv("DIPGENIE_LAMBDA",lambda,1);
    return normalized_weights(60,7);
}
static bool rejected(const char*lambda) {
    try {with(lambda);} catch(const std::invalid_argument&) {return true;}
    return false;
}
int main() {
    unsetenv("DIPGENIE_LAMBDA");
    const auto one=normalized_weights(60,7);
    auto same=[](NormalizedWeights x,NormalizedWeights y){return x.genotype==y.genotype&&x.contact==y.contact;};
    assert(same(with("1"),one)&&same(with("1.0"),one)&&same(with("2/2"),one));
    assert(same(with("0.5"),with("1/2"))&&same(with(".5"),with("1/2"))&&same(with("0.25/0.5"),with("1/2")));
    assert(same(with("1.5"),with("3/2"))&&!same(with("1.5"),one));
    assert(with("0").contact==0&&with("0.0").contact==0);
    for(const char*bad:{"","abc","0.5x","-1","1/0","1/-2","/2","1/","0.1234567890"}) assert(rejected(bad));
    unsetenv("DIPGENIE_LAMBDA");
    std::cout<<"PASS lambda: integers, decimals and fractions are exact; malformed values rejected\n";
}
