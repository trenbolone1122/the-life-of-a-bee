#include <cstdio>
#include <cuda_runtime.h>
#include <optix.h>
#include <optix_function_table_definition.h>
#include <optix_stubs.h>
int main(){
 auto c=cudaFree(0);
 std::printf("CUDA %s\n",cudaGetErrorString(c));
 if(c!=cudaSuccess)return 1;
 auto u=optixInit();
 if(u!=OPTIX_SUCCESS){std::printf("OptiX init error %d\n",int(u));return 2;}
 OptixDeviceContext ctx{};
 auto r=optixDeviceContextCreate(nullptr,nullptr,&ctx);
 if(r!=OPTIX_SUCCESS){std::printf("OptiX create error %d\n",int(r));return 3;}
 unsigned version=0;
 optixDeviceContextGetProperty(ctx,OPTIX_DEVICE_PROPERTY_RTCORE_VERSION,&version,sizeof(version));
 std::printf("OptiX %d context ready, RT core revision %u\n",OPTIX_VERSION,version);
 optixDeviceContextDestroy(ctx);
 return 0;
}
