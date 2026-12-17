#pragma once

#import <Metal/Metal.h>

#include <string>

namespace pylimer_tools::utils {

/**
 * @brief Process-wide shared Metal device and command queue singleton.
 *
 * Non-owning getters allow both ARC-compiled (`-fobjc-arc`) and MRC-compiled
 * translation units to share a single `MTLDevice` and `MTLCommandQueue`
 * without exposing Objective-C object instance variables in the header.
 */
class MetalContext
{
public:
  static MetalContext& instance();

  MetalContext(const MetalContext&) = delete;
  MetalContext& operator=(const MetalContext&) = delete;
  MetalContext(MetalContext&&) = delete;
  MetalContext& operator=(MetalContext&&) = delete;

  bool isAvailable() const noexcept;
  const std::string& getInitError() const noexcept;
  id<MTLDevice> getDevice() const noexcept;
  id<MTLCommandQueue> getQueue() const noexcept;

private:
  MetalContext();
  ~MetalContext() = default;
};

} // namespace pylimer_tools::utils
