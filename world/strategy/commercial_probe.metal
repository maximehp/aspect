// Compare from the same entry state. The only admitted graph is opaque
// and side-effect free. Preserve each closure's own backing storage.
      int cmp=int(kernel_data_fetch(lights,0).max_bounces)-512-306;
      ShaderData saved=sd;
      standard=(cmp==2||cmp==3);
      surface_shader_eval<node_feature_mask>(kg,state,&sd,render_buffer,path_flag);
      HxOptical first[2];
      int nc=sd.num_closure,fl=sd.flag;
      for(int i=0;i<min(nc,2);i++)first[i]=hx_read(&sd.closure[i]);
      if(cmp==1)sd.flag=saved.flag;
      else sd=saved;
      standard=(cmp!=2&&cmp!=4);
      surface_shader_eval<node_feature_mask>(kg,state,&sd,render_buffer,path_flag);
      int why=int(nc!=sd.num_closure||nc>2)+2*int(fl!=sd.flag);
      for(int i=0;i<min(2,min(nc,sd.num_closure));i++){
          HxOptical a=first[i],b=hx_read(&sd.closure[i]);
          if(a.type<0||a.type!=b.type)why|=4;
          if(!all(a.weight==b.weight))why|=8;
          if(!all(a.N==b.N))why|=16;
          if(!all(a.rough==b.rough))why|=32;
          if(!all(a.f0==b.f0))why|=64;
          if(!hx_near(a,b,.000001f))why|=128;
      }
      device float *witness=film_pass_pixel_render_buffer(kg,state,render_buffer);
      film_write_pass_spectrum(witness+kernel_data.film.pass_combined,float3(1.f,float(why),
                            why?float(1+int(object_pass_id(kg,sd.object))):0.f));
      standard=false;
