extends CompositorEffect

var rd = RenderingServer.get_rendering_device()
var shader: RID
var pipeline: RID
var observed := Vector2i.ZERO
var calls := 0

func _init():
	effect_callback_type = EFFECT_CALLBACK_TYPE_POST_TRANSPARENT
	access_resolved_color = true
	var source = RDShaderSource.new()
	source.source_compute = FileAccess.get_file_as_string("res://display.txt")
	var spirv = rd.shader_compile_spirv_from_source(source)
	assert(spirv.compile_error_compute == "", spirv.compile_error_compute)
	shader = rd.shader_create_from_spirv(spirv)
	pipeline = rd.compute_pipeline_create(shader)

func _render_callback(_kind, data):
	var buffers = data.get_render_scene_buffers()
	observed = buffers.get_internal_size()
	var u = RDUniform.new()
	u.uniform_type = RenderingDevice.UNIFORM_TYPE_IMAGE
	u.binding = 0
	u.add_id(buffers.get_color_layer(0))
	var set_id = UniformSetCacheRD.get_cache(shader, 0, [u])
	var list = rd.compute_list_begin()
	rd.compute_list_bind_compute_pipeline(list, pipeline)
	rd.compute_list_bind_uniform_set(list, set_id, 0)
	rd.compute_list_dispatch(list, ceili(observed.x/8.0), ceili(observed.y/8.0), 1)
	rd.compute_list_end()
	calls += 1

func _notification(what):
	if what == NOTIFICATION_PREDELETE and shader.is_valid():
		rd.free_rid(shader)
