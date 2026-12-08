#ifndef STACI_FLUSHING_H
#define STACI_FLUSHING_H
#include <string>
#include <vector>
namespace flushing {
int run(int argc, char **argv);
// Read-only input inspection, shared with the validator. Never solves hydraulics.
std::vector<std::string> inspect_input(const std::string &path);
}
#endif
