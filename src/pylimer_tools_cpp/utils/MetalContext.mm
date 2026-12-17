#include "MetalContext.h"

namespace pylimer_tools::utils {

namespace {

  bool available = false;
  std::string initError;
  id<MTLDevice> device = nil;
  id<MTLCommandQueue> queue = nil;

} // namespace

MetalContext&
MetalContext::instance()
{
  static MetalContext ctx;
  return ctx;
}

MetalContext::MetalContext()
{
  @autoreleasepool {
    device = MTLCreateSystemDefaultDevice();
    if (!device) {
      initError = "No Metal device found.";
      return;
    }

    queue = [device newCommandQueue];
    if (!queue) {
      initError = "Failed to create Metal command queue.";
      return;
    }

    available = true;
  }
}

bool
MetalContext::isAvailable() const noexcept
{
  return available;
}

const std::string&
MetalContext::getInitError() const noexcept
{
  return initError;
}

id<MTLDevice>
MetalContext::getDevice() const noexcept
{
  return device;
}

id<MTLCommandQueue>
MetalContext::getQueue() const noexcept
{
  return queue;
}

} // namespace pylimer_tools::utils
