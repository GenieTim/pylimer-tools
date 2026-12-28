#include "MetalContext.h"

#include "utilityMacros.h"

#include <iostream>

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

namespace {

  std::string describe(NSError* error)
  {
    return error != nil ? [[error localizedDescription] UTF8String]
                        : "unknown error";
  }

} // namespace

void
commitAndWait(id<MTLCommandBuffer> cmd)
{
  [cmd commit];
  [cmd waitUntilCompleted];
  RUNTIME_EXP_IFN(cmd.status == MTLCommandBufferStatusCompleted,
                  "Metal command buffer failed: " + describe(cmd.error));
}

id<MTLComputePipelineState>
makeComputePipeline(id<MTLDevice> mtlDevice,
                    id<MTLLibrary> library,
                    NSString* functionName)
{
  id<MTLFunction> function = [library newFunctionWithName:functionName];
  if (function == nil) {
    std::cerr << "Metal kernel " << [functionName UTF8String]
              << " does not exist" << std::endl;
    return nil;
  }
  NSError* error = nil;
  id<MTLComputePipelineState> pipeline =
    [mtlDevice newComputePipelineStateWithFunction:function error:&error];
  if (pipeline == nil) {
    std::cerr << "Failed to create the Metal pipeline " <<
      [functionName UTF8String] << ": " << describe(error) << std::endl;
  }
  return pipeline;
}

id<MTLBuffer>
makeSharedBuffer(id<MTLDevice> mtlDevice, const size_t bytes)
{
  id<MTLBuffer> buffer =
    [mtlDevice newBufferWithLength:bytes options:MTLResourceStorageModeShared];
  RUNTIME_EXP_IFN(buffer != nil,
                  "Failed to allocate a Metal buffer of " +
                    std::to_string(bytes) + " bytes");
  return buffer;
}

id<MTLBuffer>
makePrivateBuffer(id<MTLDevice> mtlDevice, const size_t bytes)
{
  id<MTLBuffer> buffer =
    [mtlDevice newBufferWithLength:bytes options:MTLResourceStorageModePrivate];
  RUNTIME_EXP_IFN(buffer != nil,
                  "Failed to allocate a private Metal buffer of " +
                    std::to_string(bytes) + " bytes");
  return buffer;
}

} // namespace pylimer_tools::utils
