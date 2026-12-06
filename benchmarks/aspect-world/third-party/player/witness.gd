extends RefCounted

var rd = RenderingServer.get_rendering_device()
var shader: RID
var pipeline: RID
var sampler: RID
var records: RID
var bindings: RID

func _init(count):
	var source = RDShaderSource.new()
	source.source_compute = FileAccess.get_file_as_string("res://witness.txt")
	var spirv = rd.shader_compile_spirv_from_source(source)
	assert(spirv.compile_error_compute == "",spirv.compile_error_compute)
	shader = rd.shader_create_from_spirv(spirv)
	pipeline = rd.compute_pipeline_create(shader)
	sampler = rd.sampler_create(RDSamplerState.new())
	var zero = PackedByteArray()
	zero.resize(321*4*count)
	records = rd.storage_buffer_create(zero.size(),zero)

func record(texture,slot,frame,full):
	if not bindings.is_valid():
		var t = RDUniform.new()
		t.uniform_type = RenderingDevice.UNIFORM_TYPE_SAMPLER_WITH_TEXTURE
		t.binding = 0
		t.add_id(sampler)
		t.add_id(RenderingServer.texture_get_rd_texture(texture,false))
		var b = RDUniform.new()
		b.uniform_type = RenderingDevice.UNIFORM_TYPE_STORAGE_BUFFER
		b.binding = 1
		b.add_id(records)
		bindings = rd.uniform_set_create([t,b],shader,0)
	var list = rd.compute_list_begin()
	rd.compute_list_bind_compute_pipeline(list,pipeline)
	rd.compute_list_bind_uniform_set(list,bindings,0)
	rd.compute_list_set_push_constant(list,PackedInt32Array([slot,frame,int(full),0]).to_byte_array(),16)
	rd.compute_list_dispatch(list,256 if full else 1,1,1)
	rd.compute_list_end()

func drain():
	return rd.buffer_get_data(records)

func release():
	for rid in [bindings,sampler,records,shader]:
		rd.free_rid(rid)
