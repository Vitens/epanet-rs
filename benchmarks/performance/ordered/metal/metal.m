// clang -O3 -fobjc-arc -framework Foundation -framework Metal metal.m -o metal-bench
// ./metal-bench
// Quantify Apple Metal launch cost for a GGA-sized DAG edge. No EPANET inputs.
// The nonlinear kernel uses synthetic turbulent Darcy-Weisbach pipes, float32
// arithmetic, no host conversion, no per-iteration copies and no sparse solve.
#import <Foundation/Foundation.h>
#import <Metal/Metal.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <time.h>

enum { N = 26683, BATCH = 32, ITER = 238, SAMPLES = 15 };
static NSString *const kernels =
    @"#include <metal_stdlib>\n"
    "using namespace metal;\n"
    "kernel void pipe(device const float4 *input [[buffer(0)]],\n"
    "                 device float2 *output [[buffer(1)]],\n"
    "                 uint i [[thread_position_in_grid]]) {\n"
    "  float4 v=input[i];\n"
    "  float q=v.x, absq=abs(q), s=v.y, rough=v.z, r=v.w;\n"
    "  float a=-0.86858896f;\n"
    "  float t=4.6184132f / pow(absq/s, 0.9f);\n"
    "  float z=rough+t;\n"
    "  float y=a*log(z), f=1.0f/(y*y);\n"
    "  float df=1.8f*f*t*a/z/y/absq;\n"
    "  float grad=2.0f*r*f*absq+df*r*absq*absq;\n"
    "  output[i]=float2(1.0f/grad,r*f*absq*q/grad);\n"
    "}\n"
    "kernel void copy_only(device const float4 *input [[buffer(0)]],\n"
    "                      device float2 *output [[buffer(1)]],\n"
    "                      uint i [[thread_position_in_grid]]) {\n"
    "  output[i]=input[i].xy;\n"
    "}\n";

static uint64_t now_ns(void) {
    return clock_gettime_nsec_np(CLOCK_UPTIME_RAW);
}
static int compare(const void *a,const void *b) {
    double x=*(const double *)a,y=*(const double *)b;
    return (x>y)-(x<y);
}
static uint64_t run(id<MTLCommandQueue> queue, id<MTLComputePipelineState> pipeline,
                    id<MTLBuffer> in, id<MTLBuffer> out, int batch, int count) {
    const MTLSize grid = MTLSizeMake(N,1,1);
    const MTLSize group = MTLSizeMake(128,1,1);
    const size_t stride = (N*2*sizeof(float)+255u)&~255u;
    uint64_t start=now_ns();
    for (int first=0;first<count;first+=batch) {
        @autoreleasepool {
            id<MTLCommandBuffer> cb = [queue commandBuffer];
            id<MTLComputeCommandEncoder> enc = [cb computeCommandEncoder];
            [enc setComputePipelineState:pipeline];
            [enc setBuffer:in offset:0 atIndex:0];
            for (int j=0;j<batch && first+j<count;j++) {
                [enc setBuffer:out offset:j*stride atIndex:1];
                [enc dispatchThreads:grid threadsPerThreadgroup:group];
            }
            [enc endEncoding];
            [cb commit];
            [cb waitUntilCompleted];
            if (cb.status != MTLCommandBufferStatusCompleted) {
                fprintf(stderr,"GPU error %s\n",cb.error.localizedDescription.UTF8String);
                exit(2);
            }
        }
    }
    return now_ns()-start;
}

int main(void) {
    @autoreleasepool {
        id<MTLDevice> d = MTLCreateSystemDefaultDevice();
        if (!d) {fprintf(stderr,"no GPU device\n"); return 1;}
        printf("Device %s unified memory %d\n",d.name.UTF8String,d.hasUnifiedMemory);
        NSError *err = nil;
        NSString *s = @"#include <metal_stdlib>\nusing namespace metal;\nkernel void test(device double* x [[buffer(0)]], uint i [[thread_position_in_grid]]) { x[i]=x[i]*x[i]; }";
        id<MTLLibrary> lib = [d newLibraryWithSource:s options:nil error:&err];
        printf("Metal double shader: %s\n",lib?"compiled":err.localizedDescription.UTF8String);
        err = nil;
        lib = [d newLibraryWithSource:kernels options:nil error:&err];
        if (!lib) {fprintf(stderr,"%s\n",err.localizedDescription.UTF8String); return 1;}
        id<MTLCommandQueue> queue = [d newCommandQueue];
        const size_t stride = (N*2*sizeof(float)+255u)&~255u;
        id<MTLBuffer> in = [d newBufferWithLength:N*4*sizeof(float) options:MTLResourceStorageModeShared];
        id<MTLBuffer> out = [d newBufferWithLength:BATCH*stride options:MTLResourceStorageModeShared];
        if (!in || !out || !queue) return 1;
        float *a=in.contents;
        for (int i=0;i<N;i++) {
            a[4*i]=(i%2==0?1:-1)*(0.15f+(i%937)/1250.0f);
            a[4*i+1]=1.0e-5f+(i%371)*4.0e-8f;
            a[4*i+2]=2.0e-5f+(i%97)*5.0e-6f;
            a[4*i+3]=0.1f+(i%239)*0.01f;
        }
        id<MTLComputePipelineState> pipelines[3];
        const int batches[3]={1,1,BATCH};
        const char *names[3]={"copy_sync","turbulent_sync","turbulent_batch32"};
        for (int k=0;k<3;k++) {
            id<MTLFunction> fn=[lib newFunctionWithName:k==0?@"copy_only":@"pipe"];
            pipelines[k]=[d newComputePipelineStateWithFunction:fn error:&err];
            if (!pipelines[k]) {fprintf(stderr,"%s\n",err.localizedDescription.UTF8String);return 1;}
            run(queue,pipelines[k],in,out,batches[k],64);
            float *b = out.contents;
            for (int i=0;i<N;i++) {
                if (!isfinite(b[2*i]) || !isfinite(b[2*i+1])) return 2;
                if (k==0 && (b[2*i]!=a[4*i] || b[2*i+1]!=a[4*i+1])) return 3;
                if (k>0 && (b[2*i]<=0 || b[2*i+1]*a[4*i]<=0)) return 4;
            }
        }
        double ms[3][SAMPLES];
        printf("ms for %d dispatches of %d elements\n",ITER,N);
        printf("round,copy_sync,turbulent_sync,turbulent_batch32\n");
        for (int r=0;r<SAMPLES;r++) {
            for (int i=0;i<3;i++) {
                int k=(r+i)%3;
                ms[k][r]=run(queue,pipelines[k],in,out,batches[k],ITER)*1.0e-6;
            }
            printf("%d,%.5f,%.5f,%.5f\n",r+1,ms[0][r],ms[1][r],ms[2][r]);
        }
        for (int k=0;k<3;k++) {
            qsort(ms[k],SAMPLES,sizeof(double),compare);
            printf("%s median %.3f ms, %.3f us per dispatch, min %.3f ms, max %.3f ms\n",names[k],
                   ms[k][SAMPLES/2],ms[k][SAMPLES/2]*1000/ITER,ms[k][0],ms[k][SAMPLES-1]);
        }
    }
}
