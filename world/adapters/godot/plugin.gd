@tool
extends EditorPlugin

const HOST = "res://addons/aspect/host.gd"

func _enable_plugin():
    if ProjectSettings.has_setting("autoload/AspectHost"):
        push_error("AspectHost is already registered. Disable the existing autoload before enabling the plugin.")
        return
    add_autoload_singleton("AspectHost", HOST)

func _disable_plugin():
    var path = str(ProjectSettings.get_setting("autoload/AspectHost", "")).trim_prefix("*")
    if path.begins_with("uid://"):
        path = ResourceUID.get_id_path(ResourceUID.text_to_id(path))
    if path == HOST:
        remove_autoload_singleton("AspectHost")
