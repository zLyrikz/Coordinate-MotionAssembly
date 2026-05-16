#pragma once

#include <cassert>
#include <string>

namespace spdlog {

template <typename... Args>
inline void debug(const char*, Args&&...)
{
}

template <typename... Args>
inline void debug(const std::string&, Args&&...)
{
}

} // namespace spdlog
