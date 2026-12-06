// Ordered binary64 subtraction of convex masks on a finite source. The caller
// owns the input slab and consumes the result immediately. An exhausted arena
// returns -1 so the reference implementation can process the same input.
typedef struct { double x,y,z; } Vec;
typedef struct { double u,v; Vec direction; int ready; } Vertex;
typedef struct { int start,count; double lowX,highX,lowY,highY; } Polygon;
typedef struct { double a,b,c,epsilon; } Edge;
enum { vertexLimit=32768, indexLimit=131072, cellLimit=2048, faceLimit=128, inputLimit=12288 };
static double arguments[inputLimit];
static Vertex vertices[vertexLimit];
static int indexArena[indexLimit];
static Polygon cells[2][cellLimit];
static int vertexCount,indexCount,affected;

double *inputs(void){return arguments;}
int maskBits(void){return affected;}
static double absval(double x){return __builtin_fabs(x);}
static double minval(double x,double y){return x<y?x:y;}
static double maxval(double x,double y){return x>y?x:y;}
__attribute__((import_module("env"),import_name("atan2"))) double angle(double y,double x);
static int vertex(double x,double y){
  if(vertexCount==vertexLimit)return -1;
  vertices[vertexCount]=(Vertex){.u=x,.v=y};
  return vertexCount++;
}
static int polygon(Polygon *out,const int *ids,int count){
  if(count<3 || indexCount+count>indexLimit)return 0;
  Vertex v=vertices[ids[0]];
  *out=(Polygon){indexCount,count,v.u,v.u,v.v,v.v};
  for(int i=0;i<count;i++){
    v=vertices[ids[i]];
    out->lowX=minval(out->lowX,v.u);out->highX=maxval(out->highX,v.u);
    out->lowY=minval(out->lowY,v.v);out->highY=maxval(out->highY,v.v);
    indexArena[indexCount++]=ids[i];
  }
  return 1;
}
static int hasArea(int *ids,int n){
  if(n<3)return 0;
  Vertex o=vertices[ids[0]];double area=0;
  for(int i=1;i+1<n;i++){
    Vertex p=vertices[ids[i]],q=vertices[ids[i+1]];
    area+=(p.u-o.u)*(q.v-o.v)-(p.v-o.v)*(q.u-o.u);
  }
  return area>0;
}
static double dot(Vec a,Vec b){return a.x*b.x+a.y*b.y+a.z*b.z;}
static Vec cross(Vec a,Vec b){return (Vec){a.y*b.z-a.z*b.y,a.z*b.x-a.x*b.z,a.x*b.y-a.y*b.x};}
static Vec direction(int id){
  Vertex *p=vertices+id;
  if(!p->ready){
    double *s=arguments;
    Vec v={s[0]+s[3]*p->u+s[6]*p->v,s[1]+s[4]*p->u+s[7]*p->v,s[2]+s[5]*p->u+s[8]*p->v};
    double length=__builtin_sqrt(dot(v,v));
    p->direction=(Vec){v.x/length,v.y/length,v.z/length};p->ready=1;
  }
  return p->direction;
}
// Feed each of the two children the same crossing vertex. A separating
// edge restores the original polygon, discarding previously emitted pieces.
static int subtractMask(Polygon src,const Edge *edges,int sides,Polygon *out,int begin){
  int buffers[2][faceLimit],outside[faceLimit],active=0,n=src.count,count=begin;
  if(n>=faceLimit)return -1;
  for(int i=0;i<n;i++)buffers[0][i]=indexArena[src.start+i];
  for(int e=0;e<sides;e++){
    int *current=buffers[active],*inside=buffers[1-active],pos=0,neg=0;
    double h[faceLimit];Edge edge=edges[e];
    for(int i=0;i<n;i++){
      Vertex p=vertices[current[i]];double d=edge.a*p.u+edge.b*p.v+edge.c;
      h[i]=absval(d)<=edge.epsilon?0:d;pos|=h[i]>0;neg|=h[i]<0;
    }
    if(!neg)continue;
    if(!pos)return begin;
    int ni=0,no=0;
    for(int i=0;i<n;i++){
      int j=i+1==n?0:i+1;
      if(ni+2>faceLimit || no+2>faceLimit)return -1;
      if(h[i]>=0)inside[ni++]=current[i];
      if(h[i]<=0)outside[no++]=current[i];
      if((h[i]>0 && h[j]<0)||(h[i]<0 && h[j]>0)){
        Vertex a=vertices[current[i]],b=vertices[current[j]];double t=h[i]/(h[i]-h[j]);
        int id=vertex(a.u+t*(b.u-a.u),a.v+t*(b.v-a.v));
        if(id<0)return -1;
        inside[ni++]=id;outside[no++]=id;
      }
    }
    if(!hasArea(inside,ni))return begin;
    if(hasArea(outside,no)){
      if(count==cellLimit || !polygon(out+count,outside,no))return -1;
      count++;
    }
    n=ni;active=1-active;
  }
  // Biased encoding distinguishes complete coverage from disjoint polygons.
  return count+cellLimit+1;
}
double integral(int masks,int cosine){
  vertexCount=indexCount=affected=0;
  int cursor=12,ids[faceLimit],n=(int)arguments[cursor++],active=0,count=1;
  if(n<3 || n>=faceLimit)return -1;
  for(int i=0;i<n;i++){ids[i]=vertex(arguments[cursor],arguments[cursor+1]);cursor+=2;}
  if(!polygon(cells[0],ids,n))return -1;
  for(int m=0;m<masks && count;m++){
    int sides=(int)arguments[cursor++],bit=(int)arguments[cursor++],next=0;
    if(sides<3 || sides>=faceLimit)return -1;
    double *p=arguments+cursor;cursor+=2*sides;
    double left=p[0],right=p[0],bottom=p[1],top=p[1];
    Edge edges[faceLimit];int longest=0;double longestSq=-1;
    for(int i=0;i<sides;i++){
      int j=(i+1)%sides;double x=p[2*i],y=p[2*i+1],a=y-p[2*j+1],b=p[2*j]-x,c=-(a*x+b*y);
      edges[i]=(Edge){a,b,c,32*0x1p-52*(absval(a)+absval(b)+absval(c))};
      double sq=a*a+b*b;if(sq>longestSq){longest=i;longestSq=sq;}
      left=minval(left,x);right=maxval(right,x);bottom=minval(bottom,y);top=maxval(top,y);
    }
    Edge e=edges[longest];double low=e.a*p[0]+e.b*p[1],high=low;
    for(int i=1;i<sides;i++){
      double d=e.a*p[2*i]+e.b*p[2*i+1];low=minval(low,d);high=maxval(high,d);
    }
    int thin=count>2 && high-low<.4*longestSq,cut=0;
    double pad=1e-11*(absval(e.a)+absval(e.b));low-=pad;high+=pad;
    for(int i=0;i<count;i++){
      Polygon cell=cells[active][i];Polygon *dest=cells[1-active];
      int separate=left>=cell.highX || right<=cell.lowX || bottom>=cell.highY || top<=cell.lowY;
      if(!separate && thin){
        int below=1,above=1;
        for(int k=0;k<cell.count && (below||above);k++){
          Vertex v=vertices[indexArena[cell.start+k]];double d=e.a*v.u+e.b*v.v;
          below&=d<low;above&=d>high;
        }
        separate=below||above;
      }
      if(!separate){
        int result=subtractMask(cell,edges,sides,dest,next);
        if(result<0)return -1;
        if(result>cellLimit){next=result-cellLimit-1;cut=1;continue;}
      }
      if(next==cellLimit)return -1;
      dest[next++]=cell;
    }
    if(cut)affected|=bit;
    count=next;active=1-active;
  }
  const double pi=0x1.921fb54442d18p+1;
  const Vec normal={arguments[9],arguments[10],arguments[11]};double total=0;
  for(int i=0;i<count;i++){
    Polygon q=cells[active][i];int *ids=indexArena+q.start;
    double area=0;Vec a=direction(ids[0]);
    if(cosine){
      for(int k=0;k<q.count;k++){
        Vec b=direction(ids[(k+1)%q.count]),axis=cross(a,b);double len=__builtin_sqrt(dot(axis,axis));
        if(len)area+=dot(normal,axis)*angle(len,dot(a,b))/len;
        a=b;
      }
      total+=absval(area)/(2*pi);
    }else{
      for(int k=1;k+1<q.count;k++){
        Vec b=direction(ids[k]),c=direction(ids[k+1]);
        area+=2*angle(dot(a,cross(b,c)),1+dot(a,b)+dot(b,c)+dot(c,a));
      }
      total+=absval(area)/(4*pi);
    }
  }
  return total;
}
