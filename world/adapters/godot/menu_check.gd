# Integration smoke for the pinned game. No changes to the game scripts.
extends Node

func _ready():
    process_mode = PROCESS_MODE_ALWAYS
    run.call_deferred()
    get_tree().create_timer(60).timeout.connect(func(): get_tree().quit(3))

func frames(n):
    for i in n: await RenderingServer.frame_post_draw

func click(button):
    var point = button.get_global_rect().get_center()
    var motion = InputEventMouseMotion.new()
    motion.position = point
    get_viewport().push_input(motion,true)
    for down in [true,false]:
        var event = InputEventMouseButton.new()
        event.position = point
        event.button_index = MOUSE_BUTTON_LEFT
        event.pressed = down
        get_viewport().push_input(event,true)

func escape():
    for down in [true,false]:
        var event = InputEventKey.new()
        event.keycode = KEY_ESCAPE
        event.pressed = down
        get_viewport().push_input(event,true)

func run():
    var t = get_tree()
    await frames(4)
    click(t.current_scene.find_child("PlayButton"))
    await frames(4)
    for i in 4:
        var buttons = t.current_scene.find_child("LevelButtons")
        var level = buttons.get_child(i)
        print("Menu smoke ",level.text)
        click(level)
        await frames(7)
        if not check_store(): return
        var old = t.current_scene.get_instance_id()
        var pause = t.current_scene.find_child("PauseMenu")
        escape()
        await frames(2)
        if not t.paused or not pause.visible:
            get_tree().quit(3)
            return
        click(pause.find_child("ResumeButton"))
        await frames(2)
        if t.paused:
            t.quit(3)
            return
        escape()
        await frames(2)
        click(pause.find_child("RestartButton"))
        await frames(7)
        if old==t.current_scene.get_instance_id() or not check_store():
            t.quit(3)
            return
        pause = t.current_scene.find_child("PauseMenu")
        escape()
        await frames(2)
        click(pause.find_child("ExitButton"))
        await frames(4)
    print("Menu, four level loads, pause, resume, restart and exit passed")
    t.quit()

func check_store():
    var host = get_node("/root/AspectHost")
    var vp = host.viewport
    var ok = vp and host.display and host.display.get_size()==Vector2(3840,2160) and vp.get_parent().texture==host.display
    if ok and host.mode=="aspect":
        ok = vp.disable_3d and vp.render_target_update_mode==SubViewport.UPDATE_DISABLED and host.metrics.draws>0
        if ok and host.native:
            var hard = OS.get_environment("ASPECT_HARD_RAYS") != "0"
            ok = host.metrics.get("hard",!hard) == hard and !host.metrics.get("maps",true)
            if hard: ok = ok and host.metrics.enhanced
    if not ok: get_tree().quit(3)
    return ok
