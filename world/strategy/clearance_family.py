"""Charge up to four unseparated polygons to a shared conditional law."""
from clearance_run import M
def install(e):
    def f(x,y):M.edit(e,'domain.metal',x,y)
    f('    uint4 info;','    uint4 info;uint4 more[3];')
    mark='        else if(!c.info.y){c.info.y=ptr;c.info.z=group;}'
    f(mark,mark+'''
        else if(!c.more[0].x)c.more[0]=uint4(ptr,group,0,0);
        else if(!c.more[1].x)c.more[1]=uint4(ptr,group,0,0);
        else if(!c.more[2].x)c.more[2]=uint4(ptr,group,0,0);''')
    f('        if(q.shape==1&&q.obstruction.size)q.shape=2;', '''        for(uint j=0;j<3&&q.shape==1&&c.more[j].x;j++){
            q.shape=domainFace(p+c.more[j].x,o-p[c.more[j].y].xyz,D,r,
                               2e-6f*(1+length(o)+length(D)),q.obstruction);
        }
        if(q.shape==1&&q.obstruction.size)q.shape=2;''')
