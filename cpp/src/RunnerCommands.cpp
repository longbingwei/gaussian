// R253: common runner entrypoint dispatcher (metadata-driven).
#include "gausscode/RunnerCommands.h"

#include <iostream>
#include <stdexcept>

#include "gausscode/Version.h"

namespace gausscode {
namespace {

bool isKnownCommand(RunnerProfile profile, const std::string &command) {
  for (const RunnerCommandSpec &spec : runnerCommandSpecs(profile))
    if (command == spec.name)
      return true;
  return false;
}

bool helpRequested(RunnerProfile profile,
                   const std::vector<std::string> &args) {
  for (size_t i = 0; i < args.size(); ++i) {
    const std::string &arg = args[i];
    if (arg == "--help" || arg == "-h")
      return true;
    if (arg.rfind("--", 0) != 0)
      continue;
    std::string name = arg.substr(2);
    bool hasInline = false;
    const size_t eq = name.find('=');
    if (eq != std::string::npos) {
      name = name.substr(0, eq);
      hasInline = true;
    }
    const RunnerFlagSpec *spec = findRunnerFlag(profile, name);
    if (spec && spec->takesValue && !hasInline)
      ++i;
  }
  return false;
}

} // namespace

int runRunnerCommand(RunnerProfile profile,
                     const std::vector<std::string> &args,
                     const std::string &program) {
  if (args.empty()) {
    std::cerr << runnerUsage(profile, program);
    return 2;
  }
  if (args[0] == "--help" || args[0] == "-h") {
    std::cout << runnerUsage(profile, program);
    return 0;
  }
  if (args[0] == "--version" || args[0] == "version") {
    std::cout << program << " " << codeVersion() << " (commit " << codeCommit()
              << ")\n";
    return 0;
  }
  const std::string command = args[0];
  if (!isKnownCommand(profile, command)) {
    std::cerr << program << ": unknown command '" << command
              << "' (use --help for commands)\n";
    return 2;
  }
  std::vector<std::string> rest(args.begin() + 1, args.end());
  if (profile == RunnerProfile::Expert && command == "basis") {
    try {
      return runExpertCommand(command, rest, program);
    } catch (const std::exception &error) {
      std::cerr << program << ": " << error.what() << "\n";
      return 2;
    }
  }
  if (helpRequested(profile, rest)) {
    std::cout << runnerUsage(profile, program + " " + command, command);
    return 0;
  }
  try {
    return profile == RunnerProfile::Easy
               ? runEasyCommand(command, rest, program)
               : runExpertCommand(command, rest, program);
  } catch (const std::exception &error) {
    std::cerr << program << ": " << error.what() << "\n";
    return 2;
  }
}

} // namespace gausscode
