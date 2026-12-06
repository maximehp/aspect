# Run headless in a disposable project containing bridge.gd and this script.
extends SceneTree

func _initialize():
    var bridge = load("res://bridge.gd").new()
    bridge.delta_materials = true
    var initial = {transforms=[null],material_overrides=[{base=[1.,0.,0.,1.],metallic=0.}]}
    var changed = initial.duplicate(true)
    changed.material_overrides[0].base[1] = 1e-10
    var metallic = changed.duplicate(true)
    metallic.material_overrides[0].metallic = 1.
    var missing = {transforms=[null]}
    for test in [[initial,false],[initial,true],[changed,false],[changed,true],
            [metallic,false],[initial,false],[missing,false],[initial,false],[initial,true]]:
        var source = test[0].duplicate(true)
        var update = bridge.update_packet(source)
        if source!=test[0] or update.has("same_materials")!=test[1] or (test[1] and update.has("material_overrides")):
            printerr("Unexpected material reuse ", update)
            quit(1)
            return
    bridge.stop()
    if bridge.update_packet(initial).has("same_materials"):
        quit(2)
        return
    print("Material delta, edit, omission and reset passed")
    quit()
