extends Node

const SIZE = Vector2i(3840,2160)
var view = SubViewport.new()
var camera = Camera3D.new()
var env = Environment.new()
var lights = []
var effect
var textures = {}
var objects = {}
var frames
var folder
var tier
var mode
var output
var indices = []
var save_ids = []
var playing = true
var cursor = 0
var shift = Vector3.ZERO
var yaw = 0.0
var pitch = 0.0
var start_us = Time.get_ticks_usec()
var start_epoch_us = roundi(Time.get_unix_time_from_system()*1e6)

func v(a):
	return Vector3(a[0],a[1],a[2])

func rgb(a):
	return Color(a[0],a[1],a[2]).linear_to_srgb()

func texture(path):
	if not path: return null
	if not textures.has(path):
		var image = Image.load_from_file(folder.path_join(path))
		assert(image != null)
		image.convert(Image.FORMAT_RGBA8)
		var err = image.generate_mipmaps()
		assert(err == OK)
		textures[path] = ImageTexture.create_from_image(image)
	return textures[path]

func vectors(file, count, width, kind):
	# Decode a packed Variant in bulk, keeping the original float32 components.
	var header = PackedInt32Array([kind,count]).to_byte_array()
	header.append_array(file.get_buffer(count*width*4))
	return bytes_to_var(header)

func load_scene():
	var scene = JSON.parse_string(FileAccess.get_file_as_string(folder.path_join("scene.json")))
	var args = OS.get_cmdline_user_args()
	frames = JSON.parse_string(FileAccess.get_file_as_string(args[3]))
	var file = FileAccess.open(args[4],FileAccess.READ)
	RenderingServer.global_shader_parameter_add("world_tint",RenderingServer.GLOBAL_VAR_TYPE_VEC3,Vector3.ONE)
	var shader = Shader.new()
	shader.code = FileAccess.get_file_as_string("res://material.txt")
	var opaque = Shader.new()
	opaque.code = shader.code.replace("if (b.a < cutoff) discard;", "")
	var mats = []
	for m in scene.materials:
		var mat = ShaderMaterial.new()
		mat.shader = shader if m.cutoff >= 0 else opaque
		mat.set_shader_parameter("base_factor",Vector4(m.base[0],m.base[1],m.base[2],m.base[3]))
		mat.set_shader_parameter("emit_factor",v(m.get("emissive",[0,0,0])))
		mat.set_shader_parameter("mr_factor",Vector2(m.metallic,m.roughness))
		mat.set_shader_parameter("cutoff",float(m.cutoff))
		mat.set_shader_parameter("mapped",bool(m.get("normal") != null))
		mat.set_shader_parameter("normal_scale",float(m.get("normalScale",1)))
		for pair in [["normal","normal_map"],["texture","base_map"],["mrTexture","mr_map"],["emissiveTexture","emit_map"]]:
			mat.set_shader_parameter(pair[1],texture(m.get(pair[0])))
		mats.append(mat)
	var total = 0
	for d in scene.draws:
		var count = file.get_32()
		var pos = vectors(file,count,3,TYPE_PACKED_VECTOR3_ARRAY)
		var normals = vectors(file,count,3,TYPE_PACKED_VECTOR3_ARRAY)
		var uv = vectors(file,count,2,TYPE_PACKED_VECTOR2_ARRAY)
		var ix = file.get_buffer(int(d.count)*4).to_int32_array()
		var arrays = []
		arrays.resize(Mesh.ARRAY_MAX)
		arrays[Mesh.ARRAY_VERTEX] = pos
		arrays[Mesh.ARRAY_NORMAL] = normals
		arrays[Mesh.ARRAY_TEX_UV] = uv
		arrays[Mesh.ARRAY_INDEX] = ix
		var instance = MeshInstance3D.new()
		instance.mesh = ArrayMesh.new()
		instance.mesh.add_surface_from_arrays(Mesh.PRIMITIVE_TRIANGLES,arrays)
		instance.cast_shadow = GeometryInstance3D.SHADOW_CASTING_SETTING_DOUBLE_SIDED
		instance.material_override = mats[int(d.material)]
		var key = int(d.object)
		if not objects.has(key):
			objects[key] = Node3D.new()
			view.add_child(objects[key])
		objects[key].add_child(instance)
		total += ix.size()
	assert(file.get_position() == file.get_length())
	print("indices=",total," draws=",scene.draws.size()," objects=",objects.size()," textures=",textures.size()," poses=",frames.size())

func setup():
	view.size = SIZE
	view.own_world_3d = true
	view.render_target_update_mode = SubViewport.UPDATE_ALWAYS
	view.scaling_3d_scale = 1.0
	view.msaa_3d = Viewport.MSAA_DISABLED if tier == "fast" else Viewport.MSAA_4X
	view.positional_shadow_atlas_size = 2048 if tier == "fast" else 4096
	view.positional_shadow_atlas_quad_0 = Viewport.SHADOW_ATLAS_QUADRANT_SUBDIV_1
	view.positional_shadow_atlas_quad_1 = Viewport.SHADOW_ATLAS_QUADRANT_SUBDIV_1
	add_child(view)
	env.background_mode = Environment.BG_COLOR
	env.ambient_light_source = Environment.AMBIENT_SOURCE_COLOR
	env.reflected_light_source = Environment.REFLECTION_SOURCE_DISABLED
	env.ssil_enabled = tier == "indirect"
	env.ssr_enabled = tier == "indirect"
	camera.environment = env
	camera.near = 0.02
	camera.far = 500
	effect = preload("res://display.gd").new()
	camera.compositor = Compositor.new()
	camera.compositor.compositor_effects = [effect]
	view.add_child(camera)
	load_scene()
	var count = frames[0].get("lights",[0,1]).size()
	if count > 2:
		for quadrant in 4:
			view.set("positional_shadow_atlas_quad_"+str(quadrant),Viewport.SHADOW_ATLAS_QUADRANT_SUBDIV_16)
	for j in count:
		var light = OmniLight3D.new()
		lights.append(light)
		light.omni_range = 100
		light.omni_attenuation = 2
		light.shadow_enabled = true
		light.shadow_bias = 0.02
		light.shadow_normal_bias = 0.5
		light.omni_shadow_mode = OmniLight3D.SHADOW_CUBE
		view.add_child(light)

func pose(i):
	var f = frames[i]
	var right = v(f.right)
	var up = v(f.up)
	var forward = v(f.forward).normalized()
	assert(abs(right.length()/up.length()-16.0/9.0)<0.0001)
	camera.fov = rad_to_deg(2*atan(up.length()))
	camera.transform = Transform3D(Basis(right.normalized(),up.normalized(),-forward).orthonormalized()*Basis.from_euler(Vector3(pitch,yaw,0)),v(f.eye)+shift)
	var points = f.get("lights",[])
	assert(points.size() == lights.size() or (points.is_empty() and lights.size()==2))
	for j in lights.size():
		var suffix = "" if j == 0 else "2"
		var power = v(points[j].power if points else f["power"+suffix])
		var peak = maxf(0.000001,maxf(power.x,maxf(power.y,power.z)))
		lights[j].position = v(points[j].position if points else f["light"+suffix])
		lights[j].light_color = rgb(power/peak)
		lights[j].light_energy = peak/PI
	env.ambient_light_color = rgb(f.ambient)
	env.background_color = rgb(f.ambient)
	RenderingServer.global_shader_parameter_set("world_tint",v(f.tint))
	for key in objects:
		var offset = v(f.offsets[key])
		if objects[key].position == offset: continue
		objects[key].position = offset
		for child in objects[key].get_children():
			child.force_update_transform()
	camera.force_update_transform()
	for light in lights: light.force_update_transform()

func _ready():
	var args = OS.get_cmdline_user_args()
	folder = args[0]
	tier = args[1]
	mode = args[2]
	assert(tier in ["fast","quality","indirect"])
	setup()
	if mode == "play" or mode == "window":
		var screen = TextureRect.new()
		screen.texture = view.get_texture()
		screen.expand_mode = TextureRect.EXPAND_IGNORE_SIZE
		screen.stretch_mode = TextureRect.STRETCH_KEEP_ASPECT_CENTERED
		screen.set_anchors_and_offsets_preset(Control.PRESET_FULL_RECT)
		add_child(screen)
	if mode != "play":
		output = args[5]
		for value in args[6].split(","): indices.append(int(value))
		if args.size() > 7:
			for value in args[7].split(","): save_ids.append(int(value))
		measure.call_deferred()

func measure():
	if mode == "present":
		var status = GDExtensionManager.load_extension("res://present.gdextension")
		assert(status == GDExtensionManager.LOAD_STATUS_OK)
	var rd = RenderingServer.get_rendering_device()
	var fence = rd.storage_buffer_create(4,PackedByteArray([1,2,3,4]))
	var queued = mode in ["pipeline","audit","serial","bare"]
	var witness = preload("res://witness.gd").new(indices.size()) if queued and mode != "bare" else null
	var rows = PackedStringArray(["frame,begin_us,updated_us,submitted_us,recorded_us" if queued else "frame,begin_us,updated_us,submitted_us,done_us"])
	print("adapter=",RenderingServer.get_video_adapter_name()," tier=",tier," mode=",mode ," script_start_us=",start_us," script_epoch_us=",start_epoch_us," msaa=",view.msaa_3d," atlas=",view.positional_shadow_atlas_size)
	for i in indices:
		if queued and indices.size() == 1024 and rows.size() == 65:
			var prefix = witness.drain() if witness else rd.buffer_get_data(fence)
			print("prefix_drained_us=",Time.get_ticks_usec()," bytes=",prefix.size())
		if mode in ["window","present"]: await get_tree().process_frame
		if mode == "present": ClassDB.class_call_static("WorldPresenter","mark",i,0)
		var before = effect.calls
		var begin = Time.get_ticks_usec()
		pose(i)
		var updated = Time.get_ticks_usec()
		RenderingServer.force_draw(mode == "window")
		var submitted = Time.get_ticks_usec()
		if witness:
			witness.record(view.get_texture().get_rid(),rows.size()-1,i,mode != "pipeline")
		var check = rd.buffer_get_data(fence) if not queued or mode == "serial" else null
		var done = Time.get_ticks_usec()
		if not queued or mode == "serial": assert(check == PackedByteArray([1,2,3,4]))
		assert(effect.calls == before+1 and effect.observed == SIZE)
		if mode == "present":
			var handle = RenderingServer.texture_get_native_handle(view.get_texture().get_rid(),false)
			assert(handle != 0)
			ClassDB.class_call_static("WorldPresenter","mark",i,handle)
			if rows.size() == 1: await get_tree().create_timer(0.35).timeout
		rows.append("%d,%d,%d,%d,%d" % [i,begin,updated,submitted,done])
		if mode == "capture" and (save_ids.is_empty() or i in save_ids):
			var image = view.get_texture().get_image()
			assert(image.get_size() == SIZE)
			var err = image.save_png(output.path_join("%06d.png"%i))
			assert(err == OK)
	if queued:
		var bytes = witness.drain() if witness else rd.buffer_get_data(fence)
		var drained = Time.get_ticks_usec()
		print("drained_us=",drained)
		if witness:
			var raw = FileAccess.open(output.path_join("witness.bin"),FileAccess.WRITE)
			raw.store_buffer(bytes)
			raw.close()
			witness.release()
		else:
			assert(bytes == PackedByteArray([1,2,3,4]))
	var file = FileAccess.open(output.path_join("throughput.csv" if queued else "frames.csv"),FileAccess.WRITE)
	file.store_string("\n".join(rows)+"\n")
	file.close()
	print("complete=",effect.calls," internal=",effect.observed," target=",view.get_texture().get_size()," device_bytes=",rd.get_memory_usage(RenderingDevice.MEMORY_TOTAL)," window=",get_window().size," refresh_hz=",DisplayServer.screen_get_refresh_rate()," vsync=",DisplayServer.window_get_vsync_mode()," draws=",RenderingServer.get_rendering_info(RenderingServer.RENDERING_INFO_TOTAL_DRAW_CALLS_IN_FRAME)," primitives=",RenderingServer.get_rendering_info(RenderingServer.RENDERING_INFO_TOTAL_PRIMITIVES_IN_FRAME))
	if mode == "present":
		await get_tree().create_timer(1.0).timeout
		ClassDB.class_call_static("WorldPresenter","mark",-1,-1)
	rd.free_rid(fence)
	get_tree().quit()

func _input(event):
	if mode != "play": return
	if event is InputEventMouseMotion and Input.is_mouse_button_pressed(MOUSE_BUTTON_LEFT):
		yaw -= event.relative.x*0.003
		pitch = clampf(pitch-event.relative.y*0.003,-1.5,1.5)
	if event is InputEventKey and event.pressed:
		match event.keycode:
			KEY_SPACE: playing = !playing
			KEY_RIGHT: cursor = (cursor+1)%frames.size()
			KEY_LEFT: cursor = posmod(cursor-1,frames.size())
			KEY_R:
				shift = Vector3.ZERO
				yaw = 0
				pitch = 0
				cursor = 0
			KEY_ESCAPE: get_tree().quit()

func _process(delta):
	if mode != "play": return
	var direction = Vector3(int(Input.is_key_pressed(KEY_D))-int(Input.is_key_pressed(KEY_A)),int(Input.is_key_pressed(KEY_E))-int(Input.is_key_pressed(KEY_Q)),int(Input.is_key_pressed(KEY_S))-int(Input.is_key_pressed(KEY_W)))
	shift += camera.basis*direction*delta*2
	pose(cursor)
	if playing: cursor = (cursor+1)%frames.size()
