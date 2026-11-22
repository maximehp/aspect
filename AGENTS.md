# Aspect renderer architecture

Work directly without subagents. Minimize Codex usage.

A candidate must construct, evaluate and compose the complete optical response exactly. A procedure that approaches the answer by choosing an accuracy, refining a representation or stopping a convergent series does not qualify, even with a proof of convergence. Restrict numerical comparisons to independent verification of an already derived exact operation.

**No approximation gets into the renderer, even temporarily.** This rule covers previews, fallbacks, experimental rendering modes, and candidates used to display the room. An error bound, a close match to a reference image, or a performance improvement does not grant an exception.

Derive the complete settled illumination from the scene geometry, materials, and lights as a compact, evaluable continuous field on its surfaces, including surfaces hidden from the camera. Preserve physical visibility boundaries, disconnected transport domains, and exact zero-light regions in that field. Use the same field for display and subsequent transport. The camera determines visibility and projection. Pixels enter only when writing the projected result to the display.

**General-purpose construction is mandatory.** Discover simplifications from authored optical relationships. Surface names, a prescribed layout, light coordinates and enumerated studio paths cannot select production equations. A studio-only derivation stays in research. Exercise the same compiler on structurally different scenes, sources and moving geometry. Record expression size, compilation time, evaluation time and memory growth. Reconsider a reduction when its cost or limited coverage prevents progress toward complete equilibrium.

When a derivation lacks an operation, record the missing operation and its acceptance criteria in `OPEN_WORK.md`, retain the verified mathematics, and continue the research there. Never bridge the gap with sampled or interpolated lighting, a fixed approximation basis, smoothing, display masks, or receiver-specific integration deferred until a field query. Numerical approximations and the path tracer may be used for independent verification outside the renderer.

Before accepting a renderer change, verify both conditions.

1. Inspect the object produced by scene preparation. It must evaluate the settled field at arbitrary surface positions, including hidden ones, without reconstructing samples, integrating light transfer on demand, or asking the caller to solve an equilibrium.
2. In the playable renderer, freeze geometry, materials, and lights. Move the camera at 160 × 90, then switch to 3840 × 2160. Measure each operation separately. Each must perform zero new light-transfer integrations and zero equilibrium solves. Record the counts for both operations.

The powered studio must produce illuminated, completed frames in both frozen-view checks. A withheld frame leaves that acceptance failed. Inspect the production import graph and field expressions, then check the shallow opaque blocker, emitting sphere, sealed and opened contacts, finite-emitter penumbra, moved slat, hidden artwork cavity and full-room path reference. Time fresh studio poses only after physical and architectural acceptance.

Read this file and the current entries of `OPEN_WORK.md` when resuming after compaction or in a new thread. Keep every outstanding requirement, defect, failed acceptance and unverified claim in that list. Record dependencies and the next operation for blocked or deferred work. Preserve the scope and identity of split or superseded items. Close an item only with recorded evidence meeting its acceptance criteria or an explicit waiver for that item. At handoff reconcile the original request, the list and new evidence.
