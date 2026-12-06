        auto &geo=geometry[v.packet*depth+submitted%depth];
        T *out=(T*)geo.vertices.contents;
        for(int j=0;j<count;j++){
            Face f=fs[j];
            for(int corner:{0,1,3,0,3,2}){
                T q;q[int(f.ax.x)]=f.ax.w;
                q[int(f.ax.y)]=f.box[(corner&1)?2:0];
                q[int(f.ax.z)]=f.box[(corner&2)?3:1];
                *out++=q;
            }
        }
