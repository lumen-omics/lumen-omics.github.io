# Explore tissue in 3D

Twelve sections of the mouse hypothalamus, stacked. Drag to turn them.

![Ependymal cells with a surface around them: the wall of the third ventricle.](img/three-d-1.webp)

## Steps

1. Click “Ependymal” in “Cell groups”.
2. Run [3D surface](f-surface.md). It prints: “Surface of Ependymal: 23,848 triangles.”
3. Highlight another group and run it again to add a second surface.

## Your own sections

A file needs three columns in `obsm["spatial"]`, or sections that you align in Python:

```
lm.volume.stack(a, "section", spacing=10)
```

This turns and shifts each section until it fits the one before, and places it at its depth. Sections must not be mirrored.

## Take care

Neighbor graphs in 3D link cells between sections only if the sections are close. Here they lie 50 µm apart, so almost all links stay inside a section.
