# Disposable interactive-path smoke. Push a real click into the unmodified menu.
extends Node
func _ready():
    process_mode=PROCESS_MODE_ALWAYS
    run.call_deferred()
    get_tree().create_timer(100).timeout.connect(func():get_tree().quit(3))

func run():
    var t=get_tree()
    for i in 5:await RenderingServer.frame_post_draw
    var point=t.current_scene.find_child("PlayBtn").get_global_rect().get_center()
    var motion=InputEventMouseMotion.new()
    motion.position=point
    get_viewport().push_input(motion,true)
    for pressed in [true,false]:
        var mouse=InputEventMouseButton.new()
        mouse.position=point
        mouse.button_index=MOUSE_BUTTON_LEFT
        mouse.pressed=pressed
        get_viewport().push_input(mouse,true)
    var h=get_node_or_null("/root/AspectHost")
    var w=get_window()
    var seen=0
    for i in 12000:
        await RenderingServer.frame_post_draw
        if w.get_camera_3d() and w.get_texture().get_size()==Vector2(3840,2160):
            if h and (not w.disable_3d or not h.display or h.display.get_size()!=Vector2(3840,2160)):continue
            seen+=1
            if seen==8:
                print("MENU TO NATIVE GAME PASSED")
                t.quit()
                return
    t.quit(3)
