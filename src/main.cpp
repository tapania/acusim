#include "project.hpp"
#include <fstream>
#include <iostream>
#include <stdexcept>

using namespace acusim;
int main(int argc,char** argv) try {
    string action=argc>1?argv[1]:"--help";
    if(action=="--help" || action=="help" || action=="-h") {
        std::cout<<R"(acusim 0.2 | C++20 speaker simulation
  acusim list | schema | example NAME
  acusim catalog | job NAME
  acusim validate FILE
  acusim horn-mesh FILE
  acusim diagnose FILE
  acusim analyze FILE
  acusim tolerance JOB
  acusim polar FILE
  acusim impulse JOB
  acusim room JOB
  acusim crossover JOB
  acusim simulate FILE [--summary | --csv]
  acusim reference FILE [--summary | --csv]
  acusim optimize FILE [--best]
Use - for stdin or @NAME for a built-in design. Default output is JSON.
Examples:
  acusim job parts | acusim crossover -
  acusim job room | acusim room -
  acusim polar @two_way
  acusim crossover studies/crossover/two_way.json
  acusim simulate @tapped --summary
  acusim optimize @reflex --best | acusim simulate - --csv
)";
        return 0;
    }
    if(action=="--version") { std::cout<<"0.2.0\n"; return 0; }
    bool summary=false,csv=false,best=false;
    string input,raw;
    for(int i=2;i<argc;++i) {
        string arg=argv[i];
        if(arg=="--summary") summary=true;
        else if(arg=="--csv") csv=true;
        else if(arg=="--best") best=true;
        else if(input.empty() && (!arg.starts_with("--"))) input=arg;
        else throw std::invalid_argument("unexpected argument "+arg);
    }
    if(best && action!="optimize") throw std::invalid_argument("--best requires optimize");
    if(action=="list" || action=="schema" || action=="catalog") {
        if(!input.empty()) throw std::invalid_argument("unexpected input");
    } else if(input.empty()) throw std::invalid_argument("missing input, see --help");
    else if(action=="example" || action=="job") raw=input;
    else if(input[0]=='@') raw=execute("example",input.substr(1));
    else {
        std::ifstream file;
        if(input!="-") {
            file.open(input);
            if(!file) throw std::invalid_argument("cannot open "+input);
        }
        auto& stream=input=="-"?std::cin:file;
        raw.assign(std::istreambuf_iterator<char>(stream),{});
    }
    auto result=execute(action,raw,summary,csv);
    if(best) {
        J r=parse(result);
        if(!r["best"]["feasible"].bool_value())
            throw std::runtime_error("no feasible result, inspect optimize without --best");
        result=r["design"].dump();
    }
    std::cout<<result<<(csv?"":"\n");
    return std::cout?0:1;
} catch(const std::exception& e) {
    std::cerr<<J(Obj{{"error",e.what()}}).dump()<<"\n";
    return 2;
}
