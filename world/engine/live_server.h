// Local transport for trusted adapters. The renderer also accepts a native
// destination texture directly via Engine::encode on the same Metal device.
#include <arpa/inet.h>
#include <sys/socket.h>
#include <unistd.h>

static void startLive(Engine &e,NSString *source,NSString *scene,bool bounce,bool reflect,bool normals,bool glass,int rough){
    e.live=true;e.capacity=MAX_LIGHTS;e.specializeCamera=true;
    e.rayDirect=e.alphaDirect=e.occlude=true;e.bounce=e.rayDonors=bounce;
    e.a.shadowSize=e.S;e.a.roughSamples=rough;
    e.features={float(reflect),float(normals),float(glass),0};
    e.init(source,scene);e.prepareLive();
}
#ifndef ASPECT_EMBEDDED
static bool receiveAll(int fd,void *dst,size_t n){
    auto p=(uint8_t*)dst;
    while(n){
        ssize_t r=recv(fd,p,n,0);
        if(r<0&&errno==EINTR)continue;
        if(r<=0)return false;
        p+=r;n-=r;
    }
    return true;
}
static bool sendAll(int fd,const void *src,size_t n){
    auto p=(const uint8_t*)src;
    while(n){
        ssize_t r=send(fd,p,n,0);
        if(r<0&&errno==EINTR)continue;
        if(r<=0)return false;
        p+=r;n-=r;
    }
    return true;
}
static int serve(int port,NSString *scene,NSString *out,bool bounce,bool reflect,bool normals,bool glass,int rough){
    const char *key=getenv("ASPECT_TOKEN");
    check(key&&strlen(key)==64,@"ASPECT_TOKEN must contain 64 ASCII bytes");
    auto fm=NSFileManager.defaultManager;
    check(![fm fileExistsAtPath:out]&&[fm createDirectoryAtPath:out withIntermediateDirectories:YES attributes:nil error:nil],@"need new output directory");
    Engine engine;
    startLive(engine,NSBundle.mainBundle.executablePath.stringByDeletingLastPathComponent,scene,bounce,reflect,normals,glass,rough);
    int listener=socket(AF_INET,SOCK_STREAM,0);
    sockaddr_in address={};address.sin_family=AF_INET;address.sin_addr.s_addr=htonl(INADDR_LOOPBACK);
    address.sin_port=htons(port);
    socklen_t size=sizeof(address);
    check(listener>=0&&!bind(listener,(sockaddr*)&address,size)&&!listen(listener,1)&&
          !getsockname(listener,(sockaddr*)&address,&size),@"cannot bind loopback");
    NSString *ready=join(out,@"port");
    check([[NSString stringWithFormat:@"%d\n",ntohs(address.sin_port)] writeToFile:ready atomically:YES encoding:NSUTF8StringEncoding error:nil],ready);
    int fd=accept(listener,nullptr,nullptr);close(listener);[fm removeItemAtPath:ready error:nil];
    int yes=1;timeval timeout={5,0};
    check(fd>=0&&!setsockopt(fd,SOL_SOCKET,SO_NOSIGPIPE,&yes,sizeof(yes))&&
          !setsockopt(fd,SOL_SOCKET,SO_RCVTIMEO,&timeout,sizeof(timeout)),@"live socket setup");
    char auth[64];check(receiveAll(fd,auth,sizeof(auth))&&timingsafe_bcmp(auth,key,sizeof(auth))==0,@"live authentication failed");
    timeout.tv_sec=0;check(!setsockopt(fd,SOL_SOCKET,SO_RCVTIMEO,&timeout,sizeof(timeout)),@"live timeout setup");
    NSMutableData *pixels=nil;
    unsigned frame=0;uint32_t length;
    while(receiveAll(fd,&length,sizeof(length)))@autoreleasepool{
        length=CFSwapInt32LittleToHost(length);
        check(length>0&&length<=64u*1024*1024,@"invalid live message length");
        NSMutableData *msg=[NSMutableData dataWithLength:length];
        if(!receiveAll(fd,msg.mutableBytes,length))break;
        double begin=us();NSError *err=nil;
        NSDictionary *pose=[NSJSONSerialization JSONObjectWithData:msg options:0 error:&err];
        check([pose isKindOfClass:NSDictionary.class],err.description?:@"expected pose");
        engine.updateLive(pose);double updated=us();
        auto cb=engine.encode(engine.target);
        [cb commit];double submitted=us();[cb waitUntilCompleted];double done=us();
        check(cb.status==MTLCommandBufferStatusCompleted,cb.error.description?:@"live command failed");
        bool image=!pose[@"pixels"]||[pose[@"pixels"] boolValue];
        if(image){
            if(!pixels)pixels=[NSMutableData dataWithLength:W*H*4];
            [engine.target getBytes:pixels.mutableBytes bytesPerRow:W*4 fromRegion:MTLRegionMake2D(0,0,W,H) mipmapLevel:0];
        }
        double read=us();struct rusage ru{};getrusage(RUSAGE_SELF,&ru);
        NSDictionary *stats=@{@"frame":@(frame++),@"width":@(W),@"height":@(H),@"bytes":@(image?pixels.length:0),
            @"gpu_ms":@((cb.GPUEndTime-cb.GPUStartTime)*1000),@"update_ms":@((updated-begin)/1000),
            @"submit_ms":@((submitted-updated)/1000),@"render_ms":@((done-submitted)/1000),
            @"total_ms":@((done-begin)/1000),@"readback_ms":@((read-done)/1000),
            @"deformed_vertices":@(engine.changedVertices),@"refits":@(engine.refits),@"enhanced":@(engine.bounce),
            @"triangles":@(engine.submitted),@"draws":@(engine.draws),@"metal_bytes":@(engine.dev.currentAllocatedSize),
            @"rss_bytes":@(ru.ru_maxrss)};
        NSData *data=[NSJSONSerialization dataWithJSONObject:stats options:0 error:&err];
        check(data!=nil,err.description);
        length=CFSwapInt32HostToLittle((uint32_t)data.length);
        if(!sendAll(fd,&length,sizeof(length))||!sendAll(fd,data.bytes,data.length)||
            (image&&!sendAll(fd,pixels.bytes,pixels.length)))break;
    }
    close(fd);printf("completed=%u\n",frame);return 0;
}

#endif
