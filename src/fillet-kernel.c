// Output composition only. Every owner interval already carries its native
// geometric coverage. A comparison reads the exact projected depth.
typedef struct { int x,end,y,id; } Run;
__attribute__((import_module("geometry"),import_name("nearer"))) int nearer(int,int,int,int);
typedef struct {Run *out; int cap,used; int *stats;} View;
static void emit(View *v,int x,int end,int y,int owner){
  if(v->used && v->used<=v->cap){
    Run *r=v->out+v->used-1;
    if(r->end==x && r->y==y && r->id==owner){r->end=end;return;}
  }
  if(v->used<v->cap)v->out[v->used]=(Run){x,end,y,owner};
  v->used++;
}
static int first(const int *ids,int n,int x,int y){
  int best=ids[0];
  for(int j=1;j<n;j++)if(nearer(ids[j],best,x,y))best=ids[j];
  return best;
}
static void span(View *v,const int *ids,int n,int planar,int x,int end,int y){
  int owner=n>1?first(ids,n,x,y):ids[0];
  // Inverse depths on a sheet are affine. A sheet in front at both
  // ends of the common span is in front on its entire integer interval.
  if(n>1 && x+1<end && (!planar || first(ids,n,end-1,y)!=owner)){
    int m=x+(end-x)/2;
    span(v,ids,n,planar,x,m,y);span(v,ids,n,planar,m,end,y);return;
  }
  v->stats[end==x+1]+=end-x;v->stats[2]+=end-x;
  emit(v,x,end,y,owner);
}
int renderRuns(int n,const int *kinds,const int *rows,const int *order,const int *groups,
  int width,int height,Run *out,int cap,int *stats){
  View view={out,cap,0,stats};
  for(int y=0;y<height;y++){
    int edges[2*n+2],count=1;edges[0]=0;
    const int *row=rows+2*n*y;
    for(int i=0;i<n;i++){
      int lo=row[2*i],hi=row[2*i+1];
      if(lo>hi)continue;
      int limits[2]={lo,hi+1};
      for(int k=0;k<2;k++){
        int x=limits[k],j=count;
        if(x<=0||x>=width)continue;
        while(j&&edges[j-1]>x)j--;
        if(j&&edges[j-1]==x)continue;
        for(int t=count;t>j;t--)edges[t]=edges[t-1];
        edges[j]=x;count++;
      }
    }
    edges[count++]=width;
    for(int k=1;k<count;k++){
      int x=edges[k-1],ids[n?n:1],used=0,group=-1,planes=1;
      for(int i=0;i<n;i++){
        int id=order[i];
        if(used&&groups[i]!=group)break;
        if(x<row[2*id]||x>row[2*id+1])continue;
        ids[used++]=id;group=groups[i];planes&=!kinds[id];
      }
      if(used)span(&view,ids,used,planes,x,edges[k],y);
    }
  }
  return view.used;
}
