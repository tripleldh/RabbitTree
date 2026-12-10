#pragma once

// External programs (CCPhylo DNJ, nhmmer, hmmalign): started without a shell,
// output to files, bounded in time, and their resource use reported back.
#include <cerrno>
#include <chrono>
#include <cstring>
#include <fcntl.h>
#include <signal.h>
#include <spawn.h>
#include <stdexcept>
#include <string>
#include <sys/resource.h>
#include <sys/wait.h>
#include <thread>
#include <unistd.h>
#include <utility>
#include <vector>

extern char** environ;

namespace rabbit_tree {

struct Command {
    std::vector<std::string> arguments;
    std::string output;            // standard output; empty: inherited
    std::string errors;            // standard error; empty: follows standard output when `output` is set
    bool exclusive = false;        // refuse to overwrite `output` and `errors`
    std::vector<std::pair<std::string, std::string>> environment;  // set on top of this process's environment
    double timeout = 0;            // seconds; 0: none
};

struct ChildUsage {
    double user_seconds = 0, system_seconds = 0;
    long minor_faults = 0;
    void add(const ChildUsage& other) { user_seconds += other.user_seconds; system_seconds += other.system_seconds; minor_faults += other.minor_faults; }
};

// Runs the command to its end. Throws when it cannot be started, exits with a
// non-zero status, is killed, or outlasts its time.
inline ChildUsage run_command(const Command& command) {
    if (command.arguments.empty()) throw std::invalid_argument("Empty command");
    std::vector<std::string> strings = command.arguments;
    std::vector<char*> argv;
    for (auto& s : strings) argv.push_back(&s[0]);
    argv.push_back(nullptr);
    // The environment of the child: ours, with the given names replaced.
    std::vector<std::string> variables;
    for (char** e = environ; e && *e; ++e) {
        const char* equals = std::strchr(*e, '=');
        const std::string name = equals ? std::string(*e, size_t(equals - *e)) : std::string(*e);
        bool replaced = false;
        for (const auto& pair : command.environment) replaced = replaced || pair.first == name;
        if (!replaced) variables.emplace_back(*e);
    }
    for (const auto& pair : command.environment) variables.push_back(pair.first + "=" + pair.second);
    std::vector<char*> envp;
    for (auto& s : variables) envp.push_back(&s[0]);
    envp.push_back(nullptr);

    posix_spawn_file_actions_t actions;
    if (posix_spawn_file_actions_init(&actions)) throw std::runtime_error("Cannot prepare " + command.arguments[0]);
    const int mode = O_WRONLY | O_CREAT | (command.exclusive ? O_EXCL : O_TRUNC);
    int error = 0;
    if (!command.output.empty()) error = posix_spawn_file_actions_addopen(&actions, STDOUT_FILENO, command.output.c_str(), mode, 0644);
    if (!error && !command.errors.empty()) error = posix_spawn_file_actions_addopen(&actions, STDERR_FILENO, command.errors.c_str(), mode, 0644);
    else if (!error && !command.output.empty()) error = posix_spawn_file_actions_adddup2(&actions, STDOUT_FILENO, STDERR_FILENO);
    pid_t pid = -1;
    if (!error) error = posix_spawnp(&pid, argv[0], &actions, nullptr, argv.data(), envp.data());
    posix_spawn_file_actions_destroy(&actions);
    if (error) throw std::runtime_error("Cannot start " + command.arguments[0] + ": " + std::strerror(error));

    int status = 0;
    struct rusage usage;
    std::memset(&usage, 0, sizeof usage);
    bool expired = false;
    if (command.timeout > 0) {
        const auto deadline = std::chrono::steady_clock::now() + std::chrono::duration<double>(command.timeout);
        auto pause = std::chrono::microseconds(200);
        for (;;) {
            const pid_t done = wait4(pid, &status, WNOHANG, &usage);
            if (done == pid) break;
            if (done < 0 && errno != EINTR) throw std::runtime_error("Lost track of " + command.arguments[0]);
            if (std::chrono::steady_clock::now() >= deadline) {
                kill(pid, SIGKILL);
                while (wait4(pid, &status, 0, &usage) < 0 && errno == EINTR) {}
                expired = true;
                break;
            }
            std::this_thread::sleep_for(pause);
            if (pause < std::chrono::microseconds(5000)) pause *= 2;
        }
    } else {
        pid_t done;
        do { done = wait4(pid, &status, 0, &usage); } while (done < 0 && errno == EINTR);
        if (done != pid) throw std::runtime_error("Lost track of " + command.arguments[0]);
    }
    if (expired) throw std::runtime_error(command.arguments[0] + " did not finish within its time limit");
    if (!WIFEXITED(status) || WEXITSTATUS(status)) {
        std::string where = command.errors.empty() ? command.output : command.errors;
        throw std::runtime_error(command.arguments[0] + " failed" + (where.empty() ? std::string() : ". See " + where));
    }
    ChildUsage out;
    out.user_seconds = double(usage.ru_utime.tv_sec) + 1e-6 * double(usage.ru_utime.tv_usec);
    out.system_seconds = double(usage.ru_stime.tv_sec) + 1e-6 * double(usage.ru_stime.tv_usec);
    out.minor_faults = usage.ru_minflt;
    return out;
}

}  // namespace rabbit_tree
