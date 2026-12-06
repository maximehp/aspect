# Game-specific measurement only. No renderer or game state overrides.
extends Node
var f=-1
var tick=-1
var start=0
var last=0
var act=0
var marker: RID
var rd: RenderingDevice
var rows=[]
var done=false
var rig=[]
var path=OS.get_environment("GAME_QA")
var capture=OS.get_environment("GAME_CAPTURE")=="1"
var movie=OS.get_environment("GAME_MOVIE")=="1"
var count=int(OS.get_environment("GAME_COUNT"))
var swap=OS.get_environment("GAME_SWAP")=="1"
var samples=OS.get_environment("GAME_SAMPLES").split(",")
var active=false

func fail(why):
    push_error(why)
    done=true
    get_tree().quit(2)

func _ready():
    seed(225)
    process_physics_priority=-9999
    rd=RenderingServer.get_rendering_device()
    marker=rd.storage_buffer_create(4,PackedByteArray([1,2,3,4]))
    RenderingServer.viewport_set_measure_render_time(get_window().get_viewport_rid(),true)
    RenderingServer.frame_post_draw.connect(post)
    RenderingServer.render_loop_enabled=false

func _input(event):
    if event is InputEventMouse or event is InputEventKey or event is InputEventJoypadMotion:
        get_viewport().set_input_as_handled()

func look(p,x,y):
    var m=InputEventMouseMotion.new()
    m.relative=Vector2(x,y)
    p._unhandled_input(m)

func _physics_process(_delta):
    if done:return
    if not start:start=Time.get_ticks_usec()
    if active and Engine.get_physics_frames()%2==1:
        RenderingServer.force_draw(swap,1.0/30.0)
        if done:return
    var g=get_tree().current_scene
    if not g or not "player" in g:return
    active=true
    var p=g.player
    if !is_instance_valid(p):return fail("lost player")
    if p.zauzet and tick<0:return
    tick+=1
    if tick==0: look(p,53,0)
    if tick>=180 and tick<260:look(p,12.0,1.2)
    if tick>=260 and tick<315:look(p,1.5,-1)
    for pair in [[0,"forward",1],[53,"jump",1],[56,"jump",0],[65,"forward",0],
                 [70,"interact",1],[72,"interact",0],[150,"inventory",1],[152,"inventory",0],
                 [174,"inventory",1],[176,"inventory",0],[180,"flashlight",1],[182,"flashlight",0],
                 [252,"forward",1],[311,"forward",0],[295,"flashlight",1],[297,"flashlight",0],
                 [318,"flashlight",1],[320,"flashlight",0]]:
        if tick==pair[0]:
            act=Time.get_ticks_usec()
            if pair[2]:Input.action_press(pair[1])
            else:Input.action_release(pair[1])
    if tick==164:
        if g.inventar_ui.grid.get_child_count()!=1:return fail("pickup missing")
        g.inventar_ui.grid.get_child(0).pressed.emit()
    if tick==205 and !p.flashlight.visible:return fail("spotlight inactive")

func save(name,value):
    var stream=FileAccess.open(path+"/"+name,FileAccess.WRITE)
    stream.store_string(JSON.stringify(value,"",true,true))

func post():
    if not active or done:return
    var w=get_window()
    var cam=w.get_camera_3d()
    if !cam:return
    var barrier=Time.get_ticks_usec()
    if rd.buffer_get_data(marker)!=PackedByteArray([1,2,3,4]):return fail("drain")
    var now=Time.get_ticks_usec()
    if w.get_texture().get_size()!=Vector2(3840,2160) or w.scaling_3d_scale!=1:
        return fail("non-native %s"%w.get_texture().get_size())
    f+=1
    var g=get_tree().current_scene
    var p=g.player
    if not rig: rig=g.find_children("*","Skeleton3D",true,false)
    var bones=[]
    for sk in rig:
        if is_instance_valid(sk):
            for j in sk.get_bone_count():bones.append(sk.get_bone_pose(j))
    var state=[p.global_transform,p.velocity,g.protivnik.global_transform,cam.get_camera_transform(),cam.fov,p.svetiljka,p.flashlight.visible,p.dohvati_inventar().size()]
    var h=get_node_or_null("/root/AspectHost")
    var row={"f":f,"tick":tick,"physics":Engine.get_physics_frames(),"us":now-last if last else now-start,"action":now-act if act else 0,
        "state":var_to_bytes(state).hex_encode().sha256_text(),"bones":var_to_bytes(bones).hex_encode().sha256_text(),
        "joints":bones.size(),"items":state[-1],"lit":p.flashlight.visible,"camera":str(cam.name),
        "since_start":now,"drain_us":now-barrier,"rd":rd.get_memory_usage(RenderingDevice.MEMORY_TOTAL),"gpu":RenderingServer.viewport_get_measured_render_time_gpu(w.get_viewport_rid()),
        "draws":w.get_render_info(Viewport.RENDER_INFO_TYPE_VISIBLE,Viewport.RENDER_INFO_DRAW_CALLS_IN_FRAME),
        "shadows":w.get_render_info(Viewport.RENDER_INFO_TYPE_SHADOW,Viewport.RENDER_INFO_DRAW_CALLS_IN_FRAME),
        "triangles":w.get_render_info(Viewport.RENDER_INFO_TYPE_VISIBLE,Viewport.RENDER_INFO_PRIMITIVES_IN_FRAME),
        "all_draws":RenderingServer.get_rendering_info(RenderingServer.RENDERING_INFO_TOTAL_DRAW_CALLS_IN_FRAME),
        "all_primitives":RenderingServer.get_rendering_info(RenderingServer.RENDERING_INFO_TOTAL_PRIMITIVES_IN_FRAME)}
    act=0
    last=now
    if h:
        row.metrics=h.metrics.duplicate()
        row.packet=h.packet
        if capture:
            var common=h.pose.duplicate()
            common.erase("enhanced")
            row.pose=var_to_bytes(common).hex_encode().sha256_text()
        if "audit" in h:row.audit=h.audit.duplicate()
    row.probe_us=Time.get_ticks_usec()-now
    rows.append(row)
    if capture and (str(f) in samples or movie):
        var img=w.get_texture().get_image()
        if str(f) in samples:
            if img.save_png(path+"/%04d.png"%f)!=OK:return fail("capture")
            if h:
                save("%04d.json"%f,h.pose)
                if h.mode=="aspect" and h.display.get_image().save_png(path+"/%04d-aspect.png"%f)!=OK:return fail("native texture")
        if movie:
            img.resize(960,540,Image.INTERPOLATE_LANCZOS)
            if img.save_jpg(path+"/%04d.jpg"%f,0.96)!=OK:return fail("movie")
    if f+1==count:
        done=true
        save("rows.json",rows)
        get_tree().quit()

func _exit_tree():
    if rd and marker.is_valid():rd.free_rid(marker)
