#pragma once
// Per-component recombination budget R from a chromosome recombination-rate table.
// E[R] = (L-1)(H-1)/H * (1 - exp(-4 Ne r / H)),  R = 2 * round(E[R])  (Li and Stephens copying model).
#include <cmath>
#include <cstdint>
#include <fstream>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>

namespace hic::recombination {

// Human sex-averaged rates (cM/Mb), Table 1 of Jensen-Seaman et al. 2004,
// Genome Res 14:528-538, doi:10.1101/gr.1970304. chrY has no entry (R = 0).
inline const char*human_table() {
    return "chr1\t1.12\nchr2\t1.07\nchr3\t1.11\nchr4\t1.07\nchr5\t1.14\nchr6\t1.12\nchr7\t1.16\n"
           "chr8\t1.15\nchr9\t1.20\nchr10\t1.31\nchr11\t1.14\nchr12\t1.30\nchr13\t1.37\nchr14\t1.41\n"
           "chr15\t1.66\nchr16\t1.45\nchr17\t1.68\nchr18\t1.57\nchr19\t1.78\nchr20\t1.69\nchr21\t2.06\n"
           "chr22\t2.10\nchrX\t1.21\n";
}

// Lines: name<TAB>rate_cM_per_Mb; blank lines and lines starting with '#' are ignored.
inline std::map<std::string,double> parse(std::istream&in,const std::string&source) {
    std::map<std::string,double> rates;std::string line;size_t number=0;
    while(std::getline(in,line)) {
        ++number;
        if(!line.empty()&&line.back()=='\r')line.pop_back();
        if(line.empty()||line[0]=='#')continue;
        std::istringstream row(line);std::string name,value,extra;
        if(!(row>>name>>value)||(row>>extra))
            throw std::runtime_error(source+":"+std::to_string(number)+": expected <name> <rate cM/Mb>");
        size_t end=0;double rate=std::stod(value,&end);
        if(end!=value.size()||!std::isfinite(rate)||rate<0)
            throw std::runtime_error(source+":"+std::to_string(number)+": invalid rate");
        if(!rates.emplace(name,rate).second)throw std::runtime_error(source+": duplicate name "+name);
    }
    if(rates.empty())throw std::runtime_error(source+": no rates");
    return rates;
}

inline std::map<std::string,double> load(const std::string&path) {
    if(path.empty()){std::istringstream in(human_table());return parse(in,"built-in human table");}
    std::ifstream in(path);if(!in)throw std::runtime_error("Cannot read --R-tsv "+path);
    return parse(in,path);
}

struct Budget {int R=0;double rate=0,expected=0;std::string key,note;};

// Matches the full component name, then its last PanSN field (CHM13#0#chr1 -> chr1),
// each with and without a "chr" prefix. An absent chrY is non-recombining (R = 0).
inline Budget compute(const std::map<std::string,double>&rates,const std::string&component,
                      uint64_t length,size_t haplotypes,double ne) {
    if(haplotypes<2||length<2||!(ne>0))throw std::invalid_argument("Recombination budget needs H >= 2, L >= 2 and Ne > 0");
    const auto field=component.substr(component.rfind('#')==std::string::npos?0:component.rfind('#')+1);
    auto toggle=[](const std::string&s){return s.rfind("chr",0)==0?s.substr(3):"chr"+s;};
    Budget b;
    for(const auto&key:{component,toggle(component),field,toggle(field)}) {
        auto it=rates.find(key);if(it==rates.end())continue;
        b.key=key;b.rate=it->second;break;
    }
    if(b.key.empty()) {
        if(field=="chrY"||field=="Y"){b.key=field;b.note="non-recombining chrY";return b;}
        throw std::runtime_error("No recombination rate for component "+component+"; add it to --R-tsv");
    }
    const double H=double(haplotypes),r=b.rate*1e-8;
    b.expected=double(length-1)*(H-1)/H*(-std::expm1(-4*ne*r/H));
    b.R=2*int(std::floor(b.expected+0.5));
    return b;
}
}
