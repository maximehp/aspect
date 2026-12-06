# Both renderers use the same native root canvas. macOS scales the host window.
extends Node
func _ready():
    var w=get_window()
    w.content_scale_mode=Window.CONTENT_SCALE_MODE_VIEWPORT
    w.content_scale_aspect=Window.CONTENT_SCALE_ASPECT_KEEP
    w.content_scale_size=Vector2i(3840,2160)
    w.scaling_3d_scale=1.0
