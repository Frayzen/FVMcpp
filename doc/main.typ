#set document(title: "FlimFVM documentation")
#set page(numbering: "1", margin: 2.2cm)
#set heading(numbering: "1.1")
#set text(size: 10.5pt)
#show raw.where(block: true): block.with(
  fill: luma(245),
  inset: 8pt,
  radius: 3pt,
  width: 100%,
)
#show link: underline

#align(center)[
  #text(size: 22pt, weight: "bold")[FlimFVM]

  Write a finite volume scheme as an equation, get the linear system.
]

#outline(depth: 2)

// Each file starts with level 1 headings and can also be compiled on its own
#for file in (
  "GettingStarted.typ",
  "Equations.typ",
  "Fields.typ",
  "Solving.typ",
  "Export.typ",
  "Euler.typ",
  "Mesh.typ",
  "Architecture.typ",
  "Gpu.typ",
) {
  pagebreak(weak: true)
  include file
}
