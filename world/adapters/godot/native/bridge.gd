# The pinned Metal driver exposes its queue and retained texture through
# public RenderingDevice APIs. Keep this surface alive across gameplay frames.
extends RefCounted

var display: Texture2DRD
var surface: RID
var queue: int
var texture: int
var scene: String
var source: String

var previous = []
var previous_materials = null
var delta_materials = OS.get_environment("ASPECT_FULL_MATERIALS") != "1"

func ensure_loaded():
    if ClassDB.class_exists("AspectMetal"): return true
    var base = get_script().resource_path.get_base_dir()
    var file = "runtime/aspect.gdextension" if FileAccess.file_exists(base+"/runtime/.gdignore") else "aspect.gdextension"
    return GDExtensionManager.load_extension(base.path_join(file))==GDExtensionManager.LOAD_STATUS_OK and ClassDB.class_exists("AspectMetal")

func start(path: String) -> bool:
    if RenderingServer.get_current_rendering_driver_name() != "metal" or not RenderingServer.is_on_render_thread():
        push_error("Aspect native requires Metal and single-thread rendering")
        return false
    if not ensure_loaded(): return false
    var rd = RenderingServer.get_rendering_device()
    var fmt = RDTextureFormat.new()
    fmt.width = 3840
    fmt.height = 2160
    fmt.format = RenderingDevice.DATA_FORMAT_R8G8B8A8_UNORM
    fmt.add_shareable_format(fmt.format)
    fmt.add_shareable_format(RenderingDevice.DATA_FORMAT_R8G8B8A8_SRGB)
    fmt.usage_bits = (RenderingDevice.TEXTURE_USAGE_SAMPLING_BIT |
        RenderingDevice.TEXTURE_USAGE_COLOR_ATTACHMENT_BIT | RenderingDevice.TEXTURE_USAGE_CAN_COPY_FROM_BIT)
    surface = rd.texture_create(fmt, RDTextureView.new())
    if not surface.is_valid(): return false
    queue = rd.get_driver_resource(RenderingDevice.DRIVER_RESOURCE_COMMAND_QUEUE, RID(), 0)
    texture = rd.texture_get_native_handle(surface)
    if not queue or not texture: return false
    scene = path
    source = OS.get_environment("ASPECT_SOURCE")
    if source.is_empty(): source = ProjectSettings.globalize_path(get_script().resource_path.get_base_dir().path_join("runtime"))
    display = Texture2DRD.new()
    display.texture_rd_rid = surface
    return true

func update_packet(pose: Dictionary) -> Dictionary:
    var update = pose
    if previous.size()==pose.transforms.size():
        var changes = {}
        for i in previous.size():
            if not is_same(previous[i],pose.transforms[i]): changes[str(i)] = pose.transforms[i]
        update = pose.duplicate()
        update.erase("transforms")
        update.changed_transforms = changes
    previous = pose.transforms
    # factors() returns fresh arrays and dictionaries. Keep one snapshot
    # across calls, invalidated together with this bridge on scene replacement.
    if delta_materials and pose.has("material_overrides"):
        if previous_materials != null and previous_materials == pose.material_overrides:
            if is_same(update,pose): update=pose.duplicate()
            update.erase("material_overrides")
            update.same_materials=true
        previous_materials=pose.material_overrides
    else:
        previous_materials=null
    return update

func render(pose: Dictionary) -> Dictionary:
    var t = Time.get_ticks_usec()
    var update = update_packet(pose)
    var reply = ClassDB.class_call_static("AspectMetal","render",queue,texture,source,scene,JSON.stringify(update,"",false,true))
    var stats = JSON.parse_string(reply)
    if not stats is Dictionary or stats.is_empty(): return {}
    stats.reused_materials = update.has("same_materials")
    stats.placement_updates = update.changed_transforms.size() if update.has("changed_transforms") else previous.size()
    stats.bridge_ms = (Time.get_ticks_usec()-t)/1000.0
    return stats

func stop():
    previous=[]
    previous_materials=null
    if ClassDB.class_exists("AspectMetal"):
        ClassDB.class_call_static("AspectMetal","render",0,0,"","","")
    if display:
        display.texture_rd_rid = RID()
        display = null
    if surface.is_valid():
        RenderingServer.get_rendering_device().free_rid(surface)
        surface = RID()
