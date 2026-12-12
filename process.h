#pragma once

// Launch CCPhylo and isolated RabbitTree workers without a shell.
#include <cerrno>
#include <chrono>
#include <cstring>
#include <fcntl.h>
#include <signal.h>
#include <spawn.h>
#include <stdexcept>
#include <string>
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
    bool exclusive = false;        // refuse to overwrite `output`
    std::vector<std::pair<std::string, std::string>> environment;  // set on top of this process's environment
    double timeout = 0;            // seconds; 0: none
    std::string executable;        // optional executable path when argv[0] is a display name
};


// Runs the command to its end. Throws when it cannot be started, exits with a
// non-zero status, is killed, or outlasts its time.
inline void run_command(const Command& command) {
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
    if (!error && !command.output.empty()) error = posix_spawn_file_actions_adddup2(&actions, STDOUT_FILENO, STDERR_FILENO);
    pid_t pid = -1;
    const char* path = command.executable.empty() ? argv[0] : command.executable.c_str();
    if (!error) error = posix_spawnp(&pid, path, &actions, nullptr, argv.data(), envp.data());
    posix_spawn_file_actions_destroy(&actions);
    if (error) throw std::runtime_error("Cannot start " + command.arguments[0] + ": " + std::strerror(error));

    int status = 0;
    bool expired = false;
    if (command.timeout > 0) {
        const auto deadline = std::chrono::steady_clock::now() + std::chrono::duration<double>(command.timeout);
        auto pause = std::chrono::microseconds(200);
        for (;;) {
            const pid_t done = waitpid(pid, &status, WNOHANG);
            if (done == pid) break;
            if (done < 0 && errno != EINTR) throw std::runtime_error("Lost track of " + command.arguments[0]);
            if (std::chrono::steady_clock::now() >= deadline) {
                kill(pid, SIGKILL);
                while (waitpid(pid, &status, 0) < 0 && errno == EINTR) {}
                expired = true;
                break;
            }
            std::this_thread::sleep_for(pause);
            if (pause < std::chrono::microseconds(5000)) pause *= 2;
        }
    } else {
        pid_t done;
        do { done = waitpid(pid, &status, 0); } while (done < 0 && errno == EINTR);
        if (done != pid) throw std::runtime_error("Lost track of " + command.arguments[0]);
    }
    if (expired) throw std::runtime_error(command.arguments[0] + " did not finish within its time limit");
    if (!WIFEXITED(status) || WEXITSTATUS(status)) {
        const auto& where = command.output;
        throw std::runtime_error(command.arguments[0] + " failed" + (where.empty() ? std::string() : ". See " + where));
    }
}

}  // namespace rabbit_tree
