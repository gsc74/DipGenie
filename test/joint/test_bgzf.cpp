// BGZF round trip of incompressible data at levels 1, 6 and 9: with zlib-ng the
// deflated block can exceed 64 KiB and must fall back to stored deflate.
#include "bgzf.h"
#include <cassert>
#include <cstdio>
#include <iostream>
#include <random>
#include <string>
#include <vector>
#include <unistd.h>
int main() {
    std::vector<unsigned char> data(1<<20);
    std::mt19937 rng(7);for(auto&c:data)c=static_cast<unsigned char>(rng());
    char path[]="/tmp/dipgenie-bgzf-XXXXXX";const int fd=mkstemp(path);assert(fd>=0);close(fd);
    for(const char*mode:{"w1","w6","w9"}) {
        BGZF*out=bgzf_open(path,mode);assert(out);
        assert(bgzf_write(out,data.data(),data.size())==ssize_t(data.size()));assert(bgzf_close(out)==0);
        BGZF*in=bgzf_open(path,"r");assert(in);
        std::vector<unsigned char> back(data.size());
        assert(bgzf_read(in,back.data(),back.size())==ssize_t(back.size()));bgzf_close(in);
        assert(back==data);
    }
    std::remove(path);
    std::cout<<"PASS: BGZF round trip of incompressible data (zlib "<<zlibVersion()<<")\n";
}
