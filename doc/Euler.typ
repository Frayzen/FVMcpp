= Wind tunnel

`WindTunnel` computes the flow of the air around an airfoil in 2D. The air comes from the left and leaves on the right.

```sh
./build/wind_tunnel meshes/NACA0012_airfoil_contour.vtu 16 0 1
```

The numbers are:
+ the Mach number (0.5 by default)
+ the angle of attack in degrees (0 by default)
+ the duration, as the amount of times that the incoming air crosses the tunnel (1 by default). Write `steady` to only compute the final flow.

The evolution is saved in `wind_tunnel.pvd`, with the Mach number, velocity, density, pressure and pressure coefficient of each cell. Open this file in ParaView, click on _Apply_, then on _Play_. The final flow of `steady` is saved in `wind_tunnel.vtu`.

In C++:

```cpp
WindTunnelOptions options;
options.mach = 0.5;
options.mesh.angleOfAttack = 2 * std::numbers::pi / 180;

WindTunnel tunnel(readContour("meshes/NACA0012_airfoil_contour.vtu"), options);
TimeSeriesExporter series("wind_tunnel.pvd");
for (int image = 0; image < 50; image++) {
  tunnel.solver.advance(0.1);
  MeshExporter exporter(tunnel.mesh);
  exporter.appendField(tunnel.solver.mach(), "mach");
  series.save(exporter, tunnel.solver.time());
}
auto [lift, drag] = tunnel.forces();
```

The values have no unit: the density and the speed of the sound are 1 in the incoming air. The unit of time is the one that the sound takes to travel a distance of 1. If the airfoil is 1 m long, this is about 3 ms.

== In time or steady

#table(
  columns: 3,
  [], [*`advance(duration)`*], [*`solve()`*],
  [Computes], [the evolution of the flow], [only the flow after an infinite time],
  [Time step], [the same for all the cells, limited by the smallest one], [a different one for each cell],
  [Intermediate states], [real], [without any meaning],
)

At the beginning, the air goes at full speed everywhere, as if the airfoil had just appeared. A fast flow becomes steady before the air has crossed the tunnel once. A subsonic one takes much longer, because the sound goes back and forth between the walls: use `solve` to get its final forces.

`solve` returns a `Result`: check that `converged` is true.

== The mesh

The file only has to contain the outline of the airfoil, as a single polyline or polygon. `createAirfoilTunnel` fills the air with layers of quadrilaterals, from the airfoil to the walls.

#table(
  columns: 3,
  [*Option*], [*Default*], [*Meaning*],
  [`lower`, `upper`], [(-2, -1.5), (4, 1.5)], [corners of the tunnel],
  [`stride`], [4], [only one point of the outline out of `stride` is used],
  [`layers`], [28], [amount of cells between the airfoil and the walls],
  [`angleOfAttack`], [0], [in radians, the nose goes up when it is positive],
)

For a finer mesh, divide `stride` and multiply `layers` by the same number, so that the cells stay almost square. The computation is then about 8 times longer when dividing by 2, as there are 4 times more cells and twice as many steps.

== The equations

The Euler equations are the conservation of the mass, momentum and energy of a gas without viscosity. They are not linear, so they cannot be written in a `MeshArithmetic`. `EulerSolver` solves them on any 2D mesh, given a condition for each boundary face:

#table(
  columns: 2,
  [*Condition*], [*Meaning*],
  [`Wall`], [the gas slides along it: the airfoil, the floor and the ceiling],
  [`Inlet`], [the gas comes in with the given state],
  [`Outlet`], [the gas goes out, at the pressure of the given state],
)

The flux between two cells is the HLLC one, computed from a linear reconstruction with the limiter of Venkatakrishnan. Around the strong shocks it is replaced by HLL, which is less precise but stable. When a step would give a negative density or pressure, it is computed again with a constant state in the cells around, then with a smaller time step.

== Reading the results

*There is no viscosity.* The drag has no friction, and the flow never separates from the airfoil: there is no stall, the results are wrong for large angles.

*The drag should be 0 without a shock.* What remains is the error of the scheme. For the NACA 0012 at Mach 0.5 without angle, with `solve`:

#table(
  columns: 3,
  [*`stride`, `layers`*], [*Drag coefficient*], [*Stagnation pressure coefficient*],
  [8, 14], [0.0150], [1.559],
  [4, 28], [0.0032], [1.240],
  [2, 56], [0.0007], [1.099],
  [exact, without walls], [0], [1.064],
)

*The walls change the flow*, as in an actual wind tunnel. The air is accelerated between the airfoil and the walls, and close to Mach 1 it cannot go faster than the sound there: the tunnel is choked. At Mach 0.8, the shock reaches the walls and the drag coefficient is 0.055, while it is 0.011 in a tunnel 20 chords high. Use a larger tunnel to get closer to a free flight.

*Above Mach 5 or so, real air behaves differently.* It gets so hot behind the shock that its molecules break, and its heat capacity is no longer constant. The solver computes an ideal gas at any speed: at Mach 16, it finds a temperature about 50 times higher than the one of the incoming air, which is far too much. The default mesh gives a stagnation pressure coefficient of 1.807, and the exact one for an ideal gas is 1.836.
