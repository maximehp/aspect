"""Offline code generation only. No vendor runtime or device execution."""
from pathlib import Path
import hashlib,re,subprocess,sys
import llvmlite.binding as llvm

here=Path(__file__).resolve().parent
sdk=here.parent/'include/aspect'
# Supply native arithmetic rather than relying on a vendor OpenCL library.
# Index one workgroup only. To test more records launch again on a new span.
src=r'''
#define V(x,y,z) ((float3)(x,y,z))
#define inline static inline __attribute__((always_inline))
inline float as_dot(float3 a,float3 b){return a.x*b.x+a.y*b.y+a.z*b.z;}
inline float3 as_cross(float3 a,float3 b){return a.yzx*b.zxy-a.zxy*b.yzx;}
inline float as_length(float3 a){return __builtin_sqrtf(as_dot(a,a));}
#define dot as_dot
#define cross as_cross
#define length as_length
#define fabs __builtin_fabsf
unsigned aspect_index(void);
#define get_global_id(x) aspect_index()
'''+(sdk/'contact.h').read_text()+(sdk/'shifted.h').read_text()+(sdk/'aperture.h').read_text()+(here/'contact.cl').read_text()
if '--radiance' in sys.argv:
    src=src.split('// Opaque contact, experimental.')[0]+"""
#define sqrt __builtin_sqrtf
#define int_bits(x) __builtin_astype((x),int)
"""+(sdk/'radiance.h').read_text()+(here/'radiance.cl').read_text()
if '--lens' in sys.argv:
    src=src.split('// Opaque contact, experimental.')[0]+'''
#define sqrt __builtin_sqrtf
#define int_bits(x) __builtin_astype((x),int)
#define ASPECT_LENS_POLYNOMIAL
'''+(sdk/'lens.h').read_text()+(here/'lens.cl').read_text()
if '--unroll' in sys.argv:src='#define ASPECT_UNROLL_FOUR\n'+src
if '--fixed' in sys.argv:src='#define ASPECT_FIXED_SLOTS\n'+src
ir=subprocess.check_output(['clang','-x','cl','-target','spir64','-cl-std=CL1.2','-S','-emit-llvm',
                            '-O2','-fno-math-errno','-ffp-contract=off','-','-o','-'],text=True,input=src)
llvm.initialize_all_targets()
llvm.initialize_all_asmprinters()
print('LLVM',llvm.llvm_version_info)
for triple,cpu,cc,index,ops in [
    ('nvptx64-nvidia-cuda','sm_80','ptx_kernel','llvm.nvvm.read.ptx.sreg.tid.x',['.entry contacts','ld.global','st.global','sqrt']),
    ('amdgcn-amd-amdhsa','gfx1100','amdgpu_kernel','llvm.amdgcn.workitem.id.x',['.amdhsa_kernel contacts','global_load','global_store','v_sqrt'])]:
    machine=llvm.Target.from_triple(triple).create_target_machine(cpu=cpu,opt=3)
    adapted=ir.replace('spir_kernel',cc).replace('spir_func ','').replace('@aspect_index(',f'@{index}(')
    # Clang emits an extra callable copy of every kernel. Remove that
    # unused copy so AMD needs the workitem id only at the true entry.
    adapted=re.sub(r'^define [^\n]*@__clang_ocl_kern_imp_contacts\(.*?^\}', '',adapted,flags=re.M|re.S)
    if cpu.startswith('gfx'):
        # AMDGPU allocates stack storage in private AS5, unlike SPIR.
        # Keep the original generic references through explicit flat casts.
        adapted=re.sub(r'^(  %([0-9]+)) = alloca (.*?align [0-9]+)$',
                       r'  %stack\2 = alloca \3, addrspace(5)\n\1 = addrspacecast ptr addrspace(5) %stack\2 to ptr',
                       adapted,flags=re.M)
    m=llvm.parse_assembly(adapted)
    m.triple=triple
    m.data_layout=str(machine.target_data)
    m.verify()
    for f in m.functions:
        if f.is_declaration and not f.name.startswith('llvm.'):
            raise ValueError('unresolved '+f.name)
    asm=machine.emit_assembly(m.clone())
    for op in ops:
        if op not in asm:raise ValueError((cpu,'missing',op,asm[:800]))
    print(triple,cpu,len(asm),'assembly characters',hashlib.sha256(asm.encode()).hexdigest())
    if cpu.startswith('gfx'):
        print(re.findall(r'\.amdhsa_(?:private_segment_fixed_size|next_free_[vs]gpr) \d+',asm))
        obj=machine.emit_object(m)
        if obj[:4]!=b'\x7fELF':raise ValueError('missing AMD object')
        print(len(obj),'ELF bytes')
