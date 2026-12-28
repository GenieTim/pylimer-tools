#pragma once

#import <Metal/Metal.h>

#include <cstddef>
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

/**
 * @brief Submit a command buffer and block until the GPU has executed it.
 *
 * @throws std::runtime_error with Metal's description if the GPU reports an
 * error, in which case the contents of the written buffers are undefined
 */
void
commitAndWait(id<MTLCommandBuffer> cmd);

/**
 * @brief Create the compute pipeline of a kernel function.
 *
 * @return nil, after logging the reason, if the library has no such function or
 * the pipeline cannot be created
 */
id<MTLComputePipelineState>
makeComputePipeline(id<MTLDevice> mtlDevice,
                    id<MTLLibrary> library,
                    NSString* functionName);

/**
 * @brief Allocate a buffer in shared (unified) memory.
 *
 * @throws std::runtime_error if the allocation fails
 */
id<MTLBuffer>
makeSharedBuffer(id<MTLDevice> mtlDevice, size_t bytes);

/**
 * @brief Allocate a GPU-only buffer in private memory.
 *
 * @throws std::runtime_error if the allocation fails
 */
id<MTLBuffer>
makePrivateBuffer(id<MTLDevice> mtlDevice, size_t bytes);

} // namespace pylimer_tools::utils
