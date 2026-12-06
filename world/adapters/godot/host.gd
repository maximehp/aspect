# Live scene translation. No game paths, level names or controller hooks.
extends Node

const SIZE = Vector2i(3840,2160)
var mode = OS.get_environment("ASPECT_MODE")
var root = OS.get_environment("ASPECT_SESSION")
var native_only = OS.get_environment("ASPECT_NATIVE_ONLY") == "1"
var viewport: Viewport
var display: Texture2D
var packet = ""
var pose: Dictionary
var metrics: Dictionary
var stream: StreamPeerTCP
var native
var pid = -1
var generation = 0
var failed = false
var keys = {}
var slots = {}
var mats = []
var images = {}
var target_id = 0

var background_layer: CanvasLayer
var panel: TextureRect
var private_session = false
var audit = {}
var generation_ms = 0.0
var skin_resources = {}
var mr_cache = {}
var has_skin = false
var previous_matrices = {}
var omissions = {}
var texture_bytes = 0
var geometry_bytes = 0
var is_installed = false
var graph_dirty = true
var scene_nodes = []
var scene_views = []

func invalidate(node):
    if node is Node3D or node is SubViewport: graph_dirty = true

func omitted(feature):
    if not omissions.has(feature):
        omissions[feature] = true
        push_warning("Aspect approximation or omission: "+feature)

func _ready():
    if Engine.is_editor_hint(): return
    is_installed = get_script().resource_path.begins_with("res://addons/aspect/")
    if mode.is_empty(): mode = "aspect"
    if root.is_empty():
        private_session = true
        root = OS.get_cache_dir().path_join("aspect-%d-%s"%[OS.get_process_id(),Crypto.new().generate_random_bytes(12).hex_encode()])
    if DirAccess.make_dir_recursive_absolute(root)!=OK:
        push_error("Aspect cannot create private working directory")
        return
    get_tree().node_added.connect(invalidate)
    get_tree().node_removed.connect(invalidate)
    get_tree().tree_changed.connect(_tree_changed)
    process_mode = PROCESS_MODE_ALWAYS
    RenderingServer.frame_pre_draw.connect(_render)

func _tree_changed():
    graph_dirty = true

func _exit_tree():
    if RenderingServer.frame_pre_draw.is_connected(_render):
        RenderingServer.frame_pre_draw.disconnect(_render)
    _stop()
    if private_session: DirAccess.remove_absolute(root)

func _stop():
    if native:
        native.stop()
        native = null
        display = null
    if stream:
        stream.disconnect_from_host()
        stream = null
    if pid > 0:
        for i in 100:
            if not OS.is_process_running(pid): break
            OS.delay_msec(5)
        if OS.is_process_running(pid): OS.kill(pid)
        pid = -1
    # Only files this generation created. No recursive deletion, even on error.
    if generation and packet==root+"/scene%d"%generation and OS.get_environment("ASPECT_KEEP_PACKET")!="1":
        var files = ["vertices.bin","indices.bin","weights.bin","scene.json","server/port","server"]
        files.append_array(images.values())
        files.append_array(mr_cache.values())
        for name in files:
            var path = packet+"/"+name
            if FileAccess.file_exists(path) or DirAccess.dir_exists_absolute(path):
                if DirAccess.remove_absolute(path)!=OK: push_warning("Could not retire "+path)
        if DirAccess.dir_exists_absolute(packet) and DirAccess.remove_absolute(packet)!=OK:
            push_warning("Unexpected packet contents left for launcher cleanup")
        packet = ""
        mats.clear()
        images.clear()
        slots.clear()
        keys.clear()

func fail(msg):
    if failed: return
    failed = true
    push_error(msg)
    var f = FileAccess.open(root+"/failure",FileAccess.WRITE)
    if f: f.store_string(msg)
    get_tree().quit(2)

func _start():
    if is_installed or OS.get_environment("ASPECT_NATIVE")=="1":
        native = load(get_script().resource_path.get_base_dir().path_join("aspect_bridge.gd")).new()
        if not native.start(packet+"/scene.json"): fail("Native bridge startup failed")
        return
    var out = packet+"/server"
    pid = OS.create_process(OS.get_environment("ASPECT_WORLD"),["--serve","0","--scene",packet+"/scene.json","--out",out,"--auto","--normals","--glass","--reflect"])
    if pid <= 0:
        fail("Could not start Aspect")
        return
    var port = 0
    var end = Time.get_ticks_msec()+30000
    while not port and Time.get_ticks_msec()<end and OS.is_process_running(pid):
        if FileAccess.file_exists(out+"/port"): port = FileAccess.get_file_as_string(out+"/port").to_int()
        if not port: OS.delay_msec(3)
    if not port:
        fail("Aspect did not start. Check its diagnostic above.")
        return
    stream = StreamPeerTCP.new()
    if stream.connect_to_host("127.0.0.1",port)!=OK:
        fail("Cannot connect to Aspect")
        return
    while stream.get_status()==StreamPeerTCP.STATUS_CONNECTING and Time.get_ticks_msec()<end:
        stream.poll()
        OS.delay_msec(1)
    if stream.get_status()!=StreamPeerTCP.STATUS_CONNECTED:
        fail("Aspect connection failed")
        return
    stream.set_no_delay(true)
    if stream.put_data(OS.get_environment("ASPECT_TOKEN").to_ascii_buffer())!=OK: fail("Aspect handshake failed")

func _send():
    if native:
        metrics = native.render(pose)
        display = native.display
        if metrics.is_empty(): fail("Native bridge render failed")
        return
    var started = Time.get_ticks_usec()
    var data = JSON.stringify(pose,"",false,true).to_utf8_buffer()
    stream.put_u32(data.size())
    if stream.put_data(data)!=OK:
        fail("Aspect pose write failed")
        return
    var length = stream.get_u32()
    if length==0 or length>65536:
        fail("Aspect response missing or too large")
        return
    var response = stream.get_data(length)
    if response[0]!=OK or not JSON.parse_string(response[1].get_string_from_utf8()) is Dictionary:
        fail("Invalid Aspect response")
        return
    metrics = JSON.parse_string(response[1].get_string_from_utf8())
    if metrics.get("bytes",0)!=SIZE.x*SIZE.y*4:
        fail("Unexpected Aspect store "+str(metrics))
        return
    var rgba = stream.get_data(int(metrics.bytes))
    if rgba[0]!=OK:
        fail("Incomplete Aspect store")
        return
    var received = Time.get_ticks_usec()
    var image = Image.create_from_data(SIZE.x,SIZE.y,false,Image.FORMAT_RGBA8,rgba[1])
    if display is ImageTexture: display.update(image)
    else: display = ImageTexture.create_from_image(image)
    metrics.transport_render_ms = (received-started)/1000.0
    metrics.upload_submit_ms = (Time.get_ticks_usec()-received)/1000.0

func xyz(v): return [v.x,v.y,v.z]
func rgb(c): return [c.r,c.g,c.b]
func matrix(t):
    return [[t.basis.x.x,t.basis.y.x,t.basis.z.x,t.origin.x],
            [t.basis.x.y,t.basis.y.y,t.basis.z.y,t.origin.y],
            [t.basis.x.z,t.basis.y.z,t.basis.z.z,t.origin.z]]

func save_pixels(name,w,h,pixels):
    if ClassDB.class_exists("AspectMetal"):
        return ClassDB.class_call_static("AspectMetal","write_rgba",packet+"/"+name,w,h,pixels)
    return Image.create_from_data(w,h,false,Image.FORMAT_RGBA8,pixels).save_png(packet+"/"+name)

func image_file(tex):
    var id = tex.get_instance_id()
    if not images.has(id):
        var img = tex.get_image()
        if not img or (img.is_compressed() and img.decompress()!=OK):
            fail("Unreadable texture")
            return ""
        img.convert(Image.FORMAT_RGBA8)
        var file = "map%d.png"%images.size()
        img.clear_mipmaps()
        if save_pixels(file,img.get_width(),img.get_height(),img.get_data())!=OK: fail("Texture write failed")
        images[id] = file
        texture_bytes+=img.get_data_size()
    return images[id]

func factors(m):
    if not m: return {base=[1,1,1,1],emissive=[0,0,0],metallic=0,roughness=1}
    var c = m.albedo_color.srgb_to_linear()
    return {base=[c.r,c.g,c.b,c.a],metallic=m.metallic,roughness=m.roughness,
            emissive=rgb(m.emission.srgb_to_linear()*m.emission_energy_multiplier) if m.emission_enabled else [0,0,0]}

func packed_maps(m):
    if m is ORMMaterial3D and m.orm_texture:
        return image_file(m.orm_texture)
    var maps = [m.ao_texture if m.ao_enabled else null,m.roughness_texture,m.metallic_texture]
    if not maps[0] and not maps[1] and not maps[2]: return ""
    var channels = [m.ao_texture_channel,m.roughness_texture_channel,m.metallic_texture_channel]
    var key = [maps,channels]
    if mr_cache.has(key): return mr_cache[key]
    if maps[0] and maps[0]==maps[1] and maps[1]==maps[2] and channels==[0,1,2]:
        return image_file(maps[0])
    var size = Vector2i.ONE
    for t in maps:
        if t: size = size.max(t.get_size())
    var count = size.x*size.y
    var pixels = PackedByteArray()
    pixels.resize(4*count)
    pixels.fill(255)
    for channel in 3:
        if not maps[channel]: continue
        var img = maps[channel].get_image()
        if not img or (img.is_compressed() and img.decompress()!=OK):
            fail("Unreadable material map")
            return ""
        img.convert(Image.FORMAT_RGBA8)
        if img.get_size()!=size: img.resize(size.x,size.y)
        var src = img.get_data()
        var c = channels[channel]
        if ClassDB.class_exists("AspectMetal"):
            pixels = ClassDB.class_call_static("AspectMetal","pack_channel",pixels,src,channel,c)
        elif c<4:
            for i in range(channel,count*4,4): pixels[i]=src[i-channel+c]
        else:
            for i in range(0,count*4,4): pixels[i+channel]=(src[i]+src[i+1]+src[i+2])/3
    var name = "mr%d.png"%mr_cache.size()
    if save_pixels(name,size.x,size.y,pixels)!=OK:
        fail("Cannot store packed material map")
    mr_cache[key]=name
    texture_bytes+=pixels.size()
    return name

func material(m):
    var d = factors(m)
    d.cutoff = -1
    if m:
        if m.transparency==BaseMaterial3D.TRANSPARENCY_ALPHA_SCISSOR: d.cutoff = m.alpha_scissor_threshold
        if m.transparency==BaseMaterial3D.TRANSPARENCY_ALPHA: d.blend = true
        if m.backlight_enabled:
            d.backlight = rgb(m.backlight.srgb_to_linear())
            if m.backlight_texture: omitted("backlight texture, constant only")
        var packed = packed_maps(m)
        if packed:
            d.mrTexture = packed
            d.ao = m.ao_enabled
        if m.albedo_texture: d.texture = image_file(m.albedo_texture)
        if m.normal_enabled and m.normal_texture:
            d.normal = image_file(m.normal_texture)
            d.normalScale = m.normal_scale
        if m.emission_enabled and m.emission_texture: d.emissiveTexture = image_file(m.emission_texture)
        if m.uv1_triplanar:
            d.triplanar = {scale=xyz(m.uv1_scale),offset=xyz(m.uv1_offset),sharpness=m.uv1_triplanar_sharpness}
        if m.shading_mode==BaseMaterial3D.SHADING_MODE_UNSHADED: d.unlit = true
    return d

func surfaces(nodes):
    var ret = {}
    for n in nodes:
        var mesh
        var local = Transform3D.IDENTITY
        if n is MeshInstance3D:
            mesh = n.mesh
        elif n is MultiMeshInstance3D or n is GPUParticles3D or n is CPUParticles3D or n is SpriteBase3D or n is Decal:
            omitted(n.get_class())
        elif n is CSGShape3D and n.is_root_shape():
            var pair = n.get_meshes()
            if pair.size()==2:
                local = pair[0]
                mesh = pair[1]
        if not mesh: continue
        var id = n.get_instance_id()
        if mesh is ArrayMesh and mesh.get_blend_shape_count()>0: omitted("blend shapes")
        var materials = []
        var signature = [mesh.get_instance_id()]
        for i in mesh.get_surface_count():
            var m = n.get_active_material(i) if n is MeshInstance3D else mesh.surface_get_material(i)
            if n.material_override: m = n.material_override
            if m and not m is BaseMaterial3D:
                fail("Custom shader translation is unsupported")
                return {}
            materials.append(m)
            signature.append(m.get_instance_id() if m else 0)
        ret[id] = [signature,n,mesh,materials,local]
    return ret

func _prepare(entries):
    _stop()
    var start = Time.get_ticks_usec()
    generation+=1
    packet=root+"/scene%d"%generation
    if DirAccess.make_dir_recursive_absolute(packet)!=OK:
        fail("Cannot create packet")
        return
    keys.clear()
    slots.clear()
    mats.clear()
    images.clear()
    if is_installed and not load(get_script().resource_path.get_base_dir().path_join("aspect_bridge.gd")).new().ensure_loaded():
        fail("Could not load Aspect runtime")
        return
    previous_matrices.clear()
    skin_resources.clear()
    has_skin = false
    mr_cache.clear()
    texture_bytes = 0
    var weights
    var vf = FileAccess.open(packet+"/vertices.bin",FileAccess.WRITE)
    var ix = FileAccess.open(packet+"/indices.bin",FileAccess.WRITE)
    var table = {}
    var prototypes = {}
    var scene = {instances=true,draws=[],materials=[]}
    for id in entries:
        var e = entries[id]
        var mesh = e[2]
        keys[id] = e[0]
        slots[id] = slots.size()
        for i in mesh.get_surface_count():
            var m = e[3][i]
            if not table.has(m):
                table[m] = mats.size()
                mats.append(m)
                scene.materials.append(material(m))
            var format = mesh.surface_get_format(i) if mesh is ArrayMesh else 0
            var skinned = format & Mesh.ARRAY_FORMAT_BONES and e[1] is MeshInstance3D and e[1].get_skin_reference()!=null
            var k = [mesh.get_instance_id(),i,table[m],id if skinned else 0]
            if not prototypes.has(k):
                var arr = mesh.surface_get_arrays(i)
                var p = arr[Mesh.ARRAY_VERTEX]
                var n = arr[Mesh.ARRAY_NORMAL]
                var st = arr[Mesh.ARRAY_TEX_UV]
                var indices = arr[Mesh.ARRAY_INDEX]
                if not n:
                    fail("A surface lacks normals")
                    return
                var offset = int(vf.get_position()/32)
                var skin_offset = 0
                if skinned:
                    var ref = e[1].get_skin_reference()
                    skin_resources[id] = ref
                    if not weights: weights = FileAccess.open(packet+"/weights.bin",FileAccess.WRITE)
                    has_skin = true
                    skin_offset = int(weights.get_position()/48)
                    var joints = arr[Mesh.ARRAY_BONES]
                    var mass = arr[Mesh.ARRAY_WEIGHTS]
                    var lanes = int(joints.size()/p.size())
                    if lanes not in [4,8] or mass.size()!=joints.size():
                        fail("Expected four or eight influences per vertex")
                        return
                    var data = PackedByteArray()
                    data.resize(p.size()*48)
                    data.fill(0)
                    for j in p.size():
                        for l in lanes:
                            var q = j*lanes+l
                            data.encode_u16(j*48+2*l,joints[q])
                            data.encode_float(j*48+16+4*l,mass[q])
                    weights.store_buffer(data)
                var verts = PackedFloat32Array()
                for j in p.size():
                    var uv = st[j] if st else Vector2.ZERO
                    if m and not m.uv1_triplanar:
                        uv = uv*Vector2(m.uv1_scale.x,m.uv1_scale.y)+Vector2(m.uv1_offset.x,m.uv1_offset.y)
                    verts.append_array([p[j].x,p[j].y,p[j].z,n[j].x,n[j].y,n[j].z,uv.x,uv.y])
                vf.store_buffer(verts.to_byte_array())
                if not indices: indices = PackedInt32Array(range(p.size()))
                if indices.size()%3:
                    fail("Expected a triangle list")
                    return
                var first = int(ix.get_position()/4)
                for j in range(0,indices.size(),3):
                    ix.store_32(offset+indices[j])
                    ix.store_32(offset+indices[j+2])
                    ix.store_32(offset+indices[j+1])
                prototypes[k] = {first=first,count=indices.size(),material=table[m]}
                if skinned:
                    prototypes[k].merge({skin_offset=skin_offset,vertex_start=offset,vertex_count=p.size()})
            var d = prototypes[k].duplicate()
            d.object = slots[id]
            scene.draws.append(d)
    geometry_bytes = vf.get_position()+ix.get_position()
    if weights:
        geometry_bytes+=weights.get_position()
        weights.close()
    vf.close()
    ix.close()
    var f = FileAccess.open(packet+"/scene.json",FileAccess.WRITE)
    f.store_string(JSON.stringify(scene,"",false,true))
    f.close()
    if mode=="aspect" and not failed: _start()
    generation_ms=(Time.get_ticks_usec()-start)/1000.0

func environment(env):
    var clear = RenderingServer.get_default_clear_color().srgb_to_linear()
    pose.background = rgb(clear)
    pose.ambient = rgb(clear)
    if not env: return
    if env.glow_enabled: omitted("glow")
    if env.ssao_enabled: omitted("screen-space AO")
    if env.fog_enabled:
        pose.fog = {density=env.fog_density,color=rgb(env.fog_light_color.srgb_to_linear()*env.fog_light_energy),sky_affect=env.fog_sky_affect,height=env.fog_height,height_density=env.fog_height_density}
    if env.tonemap_mode or env.adjustment_enabled:
        pose.tonemap = {mode=env.tonemap_mode,exposure=env.tonemap_exposure,white=env.tonemap_white,brightness=env.adjustment_brightness if env.adjustment_enabled else 1.0,contrast=env.adjustment_contrast if env.adjustment_enabled else 1.0,saturation=env.adjustment_saturation if env.adjustment_enabled else 1.0}
    var energy = env.background_energy_multiplier
    if env.background_mode==Environment.BG_COLOR: clear = env.background_color.srgb_to_linear()
    pose.background = rgb(clear*energy)
    var fill = clear*energy
    if env.sky and env.sky.sky_material is ProceduralSkyMaterial:
        var s = env.sky.sky_material
        var top = s.sky_top_color.srgb_to_linear()*s.sky_energy_multiplier*energy
        var h = s.sky_horizon_color.srgb_to_linear()*s.sky_energy_multiplier*energy
        var g = s.ground_horizon_color.srgb_to_linear()*s.ground_energy_multiplier*energy
        var bottom = s.ground_bottom_color.srgb_to_linear()*s.ground_energy_multiplier*energy
        if env.background_mode==Environment.BG_SKY:
            pose.sky = {zenith=rgb(top),horizon=rgb(h),ground_horizon=rgb(g),nadir=rgb(bottom),curve=s.sky_curve,ground_curve=s.ground_curve}
        # Approximate the incident sky by its spherical mean for diffuse fill.
        fill = (top.lerp(h,1.0/(1.0+0.6/s.sky_curve))+bottom.lerp(g,1.0/(1.0+0.6/s.ground_curve)))*0.5
    match env.ambient_light_source:
        Environment.AMBIENT_SOURCE_DISABLED: fill = Color.BLACK
        Environment.AMBIENT_SOURCE_COLOR: fill = env.ambient_light_color.srgb_to_linear()
    pose.ambient = rgb(fill*env.ambient_light_energy)

func _render():
    if failed: return
    var tree = get_tree()
    if graph_dirty:
        scene_nodes=tree.root.find_children("*","Node3D",true,false)
        scene_views=tree.root.find_children("*","SubViewport",true,false)
        graph_dirty=false
    var selected = []
    for vp in scene_views:
        if vp.get_camera_3d() and vp.get_parent() is TextureRect: selected.append(vp)
    if tree.root.get_camera_3d(): selected.push_front(tree.root)
    if not selected:
        if background_layer:
            background_layer.visible = false
            panel.texture = null
            tree.root.disable_3d = false
        if target_id:
            _stop()
            target_id = 0
            display = null
            viewport = null
            pose = {}
        return
    if selected.size()!=1:
        fail("Aspect currently supports one active gameplay viewport")
        return
    viewport = selected[0]
    var fresh = viewport.get_instance_id()!=target_id
    target_id = viewport.get_instance_id()
    if viewport is SubViewport and viewport.size!=SIZE: viewport.size = SIZE
    if mode=="aspect":
        if viewport is SubViewport:
            viewport.render_target_update_mode = SubViewport.UPDATE_DISABLED
        elif not background_layer:
            background_layer = CanvasLayer.new()
            background_layer.layer = -128
            add_child(background_layer)
            panel = TextureRect.new()
            panel.expand_mode = TextureRect.EXPAND_IGNORE_SIZE
            panel.mouse_filter = Control.MOUSE_FILTER_IGNORE
            background_layer.add_child(panel)
            panel.set_anchors_and_offsets_preset(Control.PRESET_FULL_RECT)
        viewport.disable_3d = true
    else:
        display = viewport.get_texture()
        if native_only: return
    var begin = Time.get_ticks_usec()
    generation_ms=0.0
    var cam = viewport.get_camera_3d()
    var world = viewport.find_world_3d()
    var nodes = []
    for n in scene_nodes:
        if n.get_world_3d()==world: nodes.append(n)
    var entries = surfaces(nodes)
    if failed: return
    if not entries:
        pose = {}
        keys.clear()
        return
    var rebuild = fresh
    for id in entries:
        if keys.get(id)!=entries[id][0]: rebuild = true
    if rebuild: _prepare(entries)
    if failed: return
    var area = viewport.get_visible_rect().size
    var ratio = area.x/maxf(1,area.y)
    var ortho = cam.projection==Camera3D.PROJECTION_ORTHOGONAL
    var extent = cam.size/2.0 if ortho else tan(deg_to_rad(cam.fov)*0.5)
    if cam.keep_aspect==Camera3D.KEEP_WIDTH: extent/=ratio
    var c = cam.get_camera_transform()
    pose = {eye=xyz(c.origin),forward=xyz(-c.basis.z),right=xyz(c.basis.x*extent*ratio),up=xyz(c.basis.y*extent),
             near=cam.near,far=cam.far,ortho=ortho,output="linear",tint=[1,1,1],lights=[],transforms=[],material_overrides=[]}
    if viewport is Window or OS.has_environment("ASPECT_LIGHTING"): pose.enhanced=OS.get_environment("ASPECT_LIGHTING")=="physical"
    environment(cam.environment if cam.environment else world.environment)
    for n in nodes:
        if not n is Light3D or not n.is_visible_in_tree(): continue
        var color = n.light_color.srgb_to_linear()*n.light_energy
        if n is DirectionalLight3D:
            pose.lights.append({direction=xyz(-n.global_basis.z.normalized()),power=rgb(color*PI),shadows=n.shadow_enabled})
        elif n is OmniLight3D:
            pose.lights.append({position=xyz(n.global_position),power=rgb(color*PI),shadows=n.shadow_enabled,range=n.omni_range,decay=n.omni_attenuation})
        elif n is SpotLight3D:
            pose.lights.append({position=xyz(n.global_position),power=rgb(color*PI),shadows=n.shadow_enabled,range=n.spot_range,decay=n.spot_attenuation,spot=xyz(-n.global_basis.z.normalized()),angle=n.spot_angle,attenuation=n.spot_angle_attenuation})
        else:
            fail("Area light unsupported")
            return
    pose.transforms.resize(slots.size())
    var bones = 0
    var palettes = {}
    if has_skin:
        pose.skin = []
        pose.skin.resize(slots.size())
    for id in entries:
        var e = entries[id]
        var n = e[1]
        if n.is_visible_in_tree() and n.layers & cam.cull_mask:
            var transform_now = n.global_transform*e[4]
            var last = previous_matrices.get(id)
            if not last or last[0]!=transform_now:
                last = [transform_now,matrix(transform_now)]
                previous_matrices[id] = last
            pose.transforms[slots[id]] = last[1]
            if skin_resources.has(id):
                var rid = skin_resources[id].get_skeleton()
                if not palettes.has(rid):
                    var palette = []
                    for j in RenderingServer.skeleton_get_bone_count(rid):
                        palette.append(matrix(RenderingServer.skeleton_bone_get_transform(rid,j)))
                    bones+=palette.size()
                    palettes[rid]=palette
                pose.skin[slots[id]]=palettes[rid]
    for m in mats: pose.material_overrides.append(factors(m))
    var translated = Time.get_ticks_usec()-begin
    if mode=="aspect":
        _send()
        if failed: return
        if viewport is Window:
            background_layer.visible = true
            if panel.texture!=display:
                panel.texture = display
                # frame_pre_draw follows the canvas redraw phase. Supply this
                # initial command immediately while TextureRect queues its own.
                var item = panel.get_canvas_item()
                RenderingServer.canvas_item_clear(item)
                RenderingServer.canvas_item_add_texture_rect(item,Rect2(Vector2.ZERO,area),display.get_rid())
        elif viewport.get_parent().texture!=display: viewport.get_parent().texture = display
    metrics.translate_ms = translated/1000.0
    audit = {generation=generation,prepare_ms=generation_ms,geometry_bytes=geometry_bytes,texture_bytes=texture_bytes,
        placements=entries.size(),skinned=skin_resources.size(),bones=bones,lights=pose.lights.size(),
        omissions=omissions.keys(),auxiliary_views=scene_views.size()}
