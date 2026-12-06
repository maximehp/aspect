# Game-specific deterministic input and measurement. Loaded only by --qa.
extends Node

var options := {}
var rows := []
var frame := -1
var session := ""
var rd: RenderingDevice
var fence: RID
var game
var tick_start := 0
var action_start := 0
var initial := 0
var previous := 0
var selected := PackedStringArray()
var ended := false
var level_begin := 0
var first_display := 0
var profile := OS.get_environment("ASPECT_DRAIN_PROFILE") == "1"
var latest_action := ""

func fail(reason):
	push_error(reason)
	ended = true
	get_tree().quit(2)

func _ready():
	seed(224)
	process_priority = 1000
	process_physics_priority = -1000
	process_mode = Node.PROCESS_MODE_ALWAYS
	var args = OS.get_cmdline_user_args()
	for i in range(args.size()-1):
		options[args[i]] = args[i+1]
	if options.get("--swap","yes")=="no":
		RenderingServer.render_loop_enabled = false
	session = options.get("--output","")
	if session.is_empty():
		fail("QA requires --output")
		return
	DirAccess.make_dir_recursive_absolute(session)
	var pid_file = FileAccess.open(session.path_join("pid"),FileAccess.WRITE)
	pid_file.store_line(str(OS.get_process_id()))
	selected = str(options.get("--save","")).split(",",false)
	rd = RenderingServer.get_rendering_device()
	fence = rd.storage_buffer_create(4,PackedByteArray([1,2,3,4]))
	RenderingServer.frame_post_draw.connect(_done)
	call_deferred("_enter_game")

var last_draw := -1

func _enter_game():
	level_begin = Time.get_ticks_usec()
	Global.level_path = "res://src/levels/"+str(options.get("--level","test_gem_level"))+".tscn"
	if get_tree().change_scene_to_file("res://src/states/game/game.tscn") != OK:
		fail("cannot start level")

func _input(e):
	# Ignore OS pointer warps from initial capture and physical input in QA.
	if e is InputEventMouse or e is InputEventKey or e is InputEventJoypadMotion:
		get_viewport().set_input_as_handled()

func _physics_process(_delta):
	# Draw after the preceding idle step and SceneTree transform flush. Fixed
	# 200 Hz physics guarantees at least one callback per logical 60 Hz frame.
	if not RenderingServer.render_loop_enabled and not ended and last_draw != Engine.get_process_frames():
		last_draw = Engine.get_process_frames()
		if last_draw > 0:
			RenderingServer.force_draw(false,1.0/60.0)
	if ended:
		return
	var node = get_tree().current_scene
	if not node or node.name != "Game" or node.players.is_empty():
		return
	game = node
	if not tick_start:
		tick_start = Time.get_ticks_usec()
	if game.state != 1:
		return
	# Exercise the game's input tracker, rigid body, spring camera and jump.
	# Use real action events, never write the marble transform or camera.
	var t = game.ticks
	for pair in [[0,"forward",true],[150,"forward",false],[150,"backward",true],
		[285,"backward",false],[365,"forward",true],[490,"jump",true],[506,"jump",false],
		[565,"forward",false],[565,"backward",true],[800,"backward",false]]:
		if t == pair[0]:
			var e = InputEventAction.new()
			e.action = pair[1]
			e.pressed = pair[2]
			e.strength = float(e.pressed)
			action_start = Time.get_ticks_usec()
			latest_action = pair[1] + ("+" if e.pressed else "-")
			get_viewport().push_input(e)
	if t >= 290 and t < 365:
		InputTracker.mouse_moved.emit(Vector2(-PI/2/75/0.0015,0))

func _done():
	if ended:
		return
	var host = get_node("/root/AspectHost")
	if not is_instance_valid(host.viewport) or not is_instance_valid(host.display):
		return
	if host.viewport.size != Vector2i(3840,2160) or host.display.get_size() != Vector2(3840,2160):
		fail("expected native game target")
		return
	# A synchronous four-byte device drain bounds the submission queue.
	# This is a CPU-visible rendering checkpoint, not proof of scanout.
	var started = Time.get_ticks_usec() if profile else 0
	if rd.buffer_get_data(fence) != PackedByteArray([1,2,3,4]):
		fail("drain failed")
		return
	var now = Time.get_ticks_usec()
	var idle = 0
	if profile:
		if rd.buffer_get_data(fence) != PackedByteArray([1,2,3,4]):
			fail("second drain failed")
			return
		idle = Time.get_ticks_usec()-now
	if not first_display:
		first_display = now
		RenderingServer.viewport_set_measure_render_time(host.viewport.get_viewport_rid(),true)
	if not is_instance_valid(game) or not tick_start:
		return
	frame += 1
	if not initial:
		initial = tick_start
		previous = tick_start
	var p = game.players[0]
	var state = [game.state, game.ticks, game.gems_collected, p.marble.global_transform,
		p.marble.linear_velocity, p.camera.global_transform, p.camera.fov]
	var row = {"frame":frame,"interval_us":now-previous,"sim_tick":game.ticks,
		"state":var_to_bytes(state).hex_encode().sha256_text(),
		"pose":var_to_bytes(host.pose).hex_encode().sha256_text(),
		"position":[p.marble.position.x,p.marble.position.y,p.marble.position.z],
		"gems":game.gems_collected,"action":latest_action,"action_us":now-action_start if action_start else 0,
		"host_gpu_ms":RenderingServer.viewport_get_measured_render_time_gpu(p.viewport.get_viewport_rid()),
		"host_cpu_ms":RenderingServer.viewport_get_measured_render_time_cpu(p.viewport.get_viewport_rid()),
		"metrics":host.metrics.duplicate(),"device":rd.get_memory_usage(RenderingDevice.MEMORY_TOTAL),
		"draws":p.viewport.get_render_info(Viewport.RENDER_INFO_TYPE_VISIBLE,Viewport.RENDER_INFO_DRAW_CALLS_IN_FRAME),
		"primitives":p.viewport.get_render_info(Viewport.RENDER_INFO_TYPE_VISIBLE,Viewport.RENDER_INFO_PRIMITIVES_IN_FRAME)}
	if profile:
		row.drain_us = now-started
		row.idle_us = idle
	rows.append(row)
	action_start = 0
	latest_action = ""
	previous = now
	if str(frame) in selected:
		var img = host.display.get_image()
		if img.get_size() != Vector2i(3840,2160) or img.save_png(session.path_join("%04d.png"%frame)) != OK:
			fail("native capture failed")
			return
		var pose_file = FileAccess.open(session.path_join("%04d.json"%frame),FileAccess.WRITE)
		pose_file.store_string(JSON.stringify(host.pose,"",true,true))
	if int(options.get("--movie-step","0")) > 0 and frame % int(options["--movie-step"]) == 0:
		var ui = get_viewport().get_texture().get_image()
		ui.resize(960,540,Image.INTERPOLATE_LANCZOS)
		if ui.save_jpg(session.path_join("%04d.jpg"%frame),0.96) != OK:
			fail("window capture failed")
	if frame+1 >= int(options.get("--count","321")):
		ended = true
		var file = FileAccess.open(session.path_join("rows.json"),FileAccess.WRITE)
		file.store_string(JSON.stringify({"rows":rows,"device":RenderingServer.get_video_adapter_name(),
			"mode":host.mode,"window":[get_window().size.x,get_window().size.y],"packet":host.packet,
			"render_scale":host.viewport.scaling_3d_scale,"msaa":host.viewport.msaa_3d,
			"level_us":first_display-level_begin,"physics":Engine.physics_ticks_per_second,"first_us":initial,"last_us":now}, "",true,true))
		get_tree().quit()

func _exit_tree():
	if rd and fence.is_valid():
		rd.free_rid(fence)
