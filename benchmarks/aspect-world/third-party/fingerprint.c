// Independent traversal of top-left RGB8 bytes decoded from the saved PNG.
#include <stdint.h>
#include <stdio.h>
int main(void) {
    static uint32_t lane[65536], result[320];
    uint8_t row[3840*3];
    for (unsigned i=0;i<65536;i++) lane[i]=2166136261u^i;
    for (unsigned y=0;y<2160;y++) {
        if (fread(row,1,sizeof row,stdin)!=sizeof row) return 1;
        for (unsigned x=0;x<3840;x++) {
            unsigned j=(3840*y+x)%65536;
            uint32_t c=row[3*x]+256u*row[3*x+1]+65536u*row[3*x+2];
            lane[j]=(lane[j]^c)*16777619u;
            if (x%480==240 && y%270==135) result[8*(y/270)+x/480]=c;
        }
    }
    if (getchar()!=EOF) return 2;
    for (unsigned i=0;i<65536;i++) result[64+i/256]^=lane[i];
    return fwrite(result,sizeof result,1,stdout)==1?0:3;
}
