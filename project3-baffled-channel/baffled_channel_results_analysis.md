# Baffled Channel — Results Analysis

Extracted text of the project report (original .docx with figures stays in Drive).

1. Geometry and Flow Configuration
The computational domain is a two-dimensional channel containing three internal baffles. The baffles are arranged alternately: the first and third baffles extend upward from the bottom wall, whereas the middle baffle extends downward from the top wall. The bulk flow direction is from left to right. This arrangement repeatedly constricts and redirects the flow, producing strong spatial variations in velocity and wall shear stress.

Figure 1. Geometry of the two-dimensional channel with three alternating baffles.
The geometry forces the fluid to pass successively through different restricted regions. Consequently, the flow accelerates where the available area is reduced and decelerates after the flow expands. The sudden changes in flow direction and area also create conditions for flow separation and recirculation.
2. Flow Streamlines
The flow streamlines were generated in CFD-Post using the velocity field. The streamline object was defined over all domains, seeded from the inlet, sampled with equally spaced points, and directed forward. A total of 150 seed points was used.

Figure 2. CFD-Post settings used to generate velocity streamlines from the inlet.

Figure 3. Velocity-colored streamline visualization through the baffled channel.

Figure 4. settings of Detailed streamline visualization showing the redirection of the flow around the baffles.

Figure 5. Detailed streamline visualization showing the redirection of the flow around the baffles.

The streamline pattern clearly demonstrates the strong influence of the alternating baffles. The fluid is redirected upward around the first baffle, downward around the second baffle, and upward again around the third baffle before leaving the channel. The velocity contours show that the flow becomes much faster in the restricted passages, with the displayed velocity scale reaching approximately 50 m/s.
2.1 Vortex and Recirculation Behavior
The baffles create strong disturbances in the flow field. Immediately upstream of a baffle, the flow is forced to decelerate and change direction, while downstream of a baffle the separated shear layer can develop as the flow enters an expanding region. Such regions are associated with recirculation and local reverse flow.
In the present streamline plots, the main feature that can be identified with confidence is the strong flow redirection and the formation of low-velocity regions near the baffle surfaces. Distinct closed vortex cores are not sufficiently resolved in the supplied streamline image to justify assigning exact vortex dimensions. However, the later X-velocity results show negative streamwise velocity at some cross-sections, which confirms that local reverse-flow regions occur in the disturbed flow.
Thus, the baffles increase flow mixing by repeatedly disturbing the main flow and generating strong velocity gradients. The downstream sides of the baffles are particularly important because separated flow and reattachment can produce significant local losses.
3. Skin Friction Coefficient on the Top Wall
The skin friction coefficient was extracted along the upper wall (up_wall) using CFD-Post. The wall was selected as the surface, Skin Friction Coefficient was used as the dependent variable, and the streamwise direction was used for the horizontal coordinate.

Figure 5. CFD-Post settings for extracting the skin friction coefficient on the upper wall.

Figure 6. Skin friction coefficient distribution along the upper wall.
The calculated distribution of C_f varies strongly along the upper wall. The variations reflect changes in the near-wall velocity gradient as the flow is accelerated, decelerated, and redirected by the baffles. The broadest high-C_f region occurs approximately between x = 0.65 and 0.82 m, where the coefficient reaches about 16 in the supplied plot.
Several very sharp peaks are also visible around x ≈ 0.43 m and x ≈ 0.88 m. These narrow peaks occur near geometric transitions and sharp baffle edges, where the local velocity gradient can change very rapidly. They should therefore be interpreted as strong local wall-shear effects rather than automatically being identified as vortex centers.
The portions of the curve where C_f approaches zero indicate locations where the wall shear stress becomes very small. When combined with the velocity and streamline results, such regions can be used to identify areas close to flow separation or reattachment.
4. Velocity Profiles at Four Cross-Sections
Velocity profiles were extracted at four streamwise cross-sections corresponding to x/L = 0, 1/3, 2/3, and 1. The surfaces selected in CFD-Post were line-x0, line-x1_3, line-x2_3, and line-x1. The vertical coordinate was used as the plotting direction, while velocity was evaluated either as velocity magnitude or as the X-velocity component.

Figure 7. CFD-Post settings used to extract velocity profiles at the four cross-sections.

Figure 8. Comparison of velocity magnitude profiles at the four cross-sections.

Figure 9. CFD-Post settings for plotting the X-velocity component.

Figure 10. Comparison of X-velocity profiles at the four cross-sections.
4.1 Velocity Magnitude
The velocity magnitude profiles demonstrate substantial redistribution of the flow after it encounters the baffles. At x/L = 0, the inlet profile is comparatively uniform and has a velocity magnitude of approximately 8–9 m/s over most of the section. At x/L = 1/3, the profile becomes highly non-uniform and reaches a maximum of approximately 43 m/s. At x/L = 2/3, the maximum is approximately 25 m/s, while at x/L = 1 the profile reaches approximately 46–47 m/s.
These variations are consistent with the changing flow area imposed by the baffles. The highest velocities occur where the flow is squeezed through a relatively narrow passage. The strongly non-uniform profiles farther downstream also demonstrate that the flow does not immediately return to a simple fully developed channel profile.
4.2 X-Velocity and Reverse Flow
The X-velocity plot provides additional information because it indicates the direction of the local flow relative to the main streamwise direction. At the inlet, the X-velocity is approximately 8–9 m/s and is positive across the section, indicating flow from inlet toward outlet.
At the downstream cross-sections, parts of the profiles become negative. A negative X-velocity means that the local fluid motion is opposite to the overall left-to-right flow direction. This is strong evidence of local reverse flow and is consistent with separated or recirculating regions generated by the baffles.
The combination of the velocity-magnitude and X-velocity plots therefore gives a clear physical interpretation: the baffles cause both high-speed jet-like regions through restricted passages and low-speed or reverse-flow regions associated with flow separation.
4.3 Summary of Velocity Profiles
Cross-section
Approx. maximum velocity magnitude
Main observation
x/L = 0
8–9 m/s
Relatively uniform inlet flow
x/L = 1/3
≈ 43 m/s
Strong acceleration and non-uniformity
x/L = 2/3
≈ 25 m/s
Strong redistribution; reverse X-velocity present
x/L = 1
≈ 46–47 m/s
Strong acceleration in the final restricted region
5. Total Pressure Drop
The inlet and outlet total pressures were obtained using the Surface Integrals function. An area-weighted average was selected for Total Pressure on each surface.

Figure 11. Area-weighted average total pressure calculated at the inlet.

Figure 12. Area-weighted average total pressure calculated at the outlet.
The extracted values are:
Location
Area-weighted average total pressure
Inlet
2629.935 Pa
Outlet
235.2566 Pa




The calculated total pressure drop is therefore approximately 2.395 kPa. The corresponding reduction relative to the inlet total pressure is about 91.1%. This percentage should be interpreted carefully because it compares area-averaged total pressure at two different cross-sections; the pressure-drop value itself is the more useful quantity for comparing channel configurations.
The pressure loss is physically consistent with the presence of the baffles. Each baffle introduces additional form drag, changes the flow direction, accelerates the fluid through a restricted passage, and is followed by deceleration and separated flow. These processes generate irreversible losses and therefore reduce total pressure between the inlet and outlet.
For a quantitative statement about how much the baffles increase the pressure drop relative to an unbaffled channel, the corresponding unbaffled-channel pressure drop would also be required. Nevertheless, for comparable flow conditions, the baffled geometry is expected to have a larger pressure loss because of the additional form and mixing losses.
The following results correspond to the second geometry (channel flow with baffles). All solver settings, boundary conditions, and mesh resolution strategy are identical to those used for the first geometry (channel flow past a cylinder); only the geometry itself was changed.
Flow Streamlines

Figure 1. Velocity streamlines colored by velocity magnitude.

Figure 2. Pathlines colored by velocity magnitude, showing flow acceleration through the constrictions formed by the baffles.
The streamlines follow the zig-zag channel formed by the alternating top and bottom baffles. The flow accelerates sharply as it is forced through each constriction (visible as the red/orange high-velocity core between opposing baffle tips) and decelerates as it expands into the wider region downstream of each baffle.
Comparison of Vortices in Front of and Behind the Baffles
Upstream of each baffle, the flow is forced to turn sharply toward the constriction, and the streamlines remain relatively smooth and attached, with only a small, weak recirculation forming in the corner directly in front of the baffle. Behind each baffle, however, the flow separates as it expands suddenly into the wider section of the channel, producing a much larger and more energetic recirculation (vortex) that occupies a significant portion of the channel behind the baffle. In other words, the vortices behind the baffles are noticeably stronger and more extensive than those in front, because flow separation is far more severe in a sudden expansion than in a gradual contraction. This asymmetry is the main source of the additional pressure loss caused by the baffles.
Skin Friction Coefficient on the Top Wall

Figure 3. Skin friction coefficient (Cf) distribution along the top wall.
Cf remains small and nearly uniform over the flat sections of the top wall, away from the baffles. Sharp, narrow spikes appear at the locations where the top-wall baffles are attached, reflecting the very high local velocity gradients at the sharp corners of the baffles. Broader humps appear just downstream of each bottom-wall constriction, where the jet of accelerated flow impinges on and shears along the top wall before separating. The largest peak occurs at the last (top) baffle, consistent with the highest local velocity reached in that constriction.
Velocity Profiles at Four Cross-Sections

Figure 4. Velocity magnitude profiles at x/L = 0, 1/3, 2/3, and 1.

Figure 5. Streamwise (x-direction) velocity profiles at the same four cross-sections.
At x/L = 0 (channel inlet, line-x0), the profile is essentially flat/uniform, corresponding to the imposed uniform inlet velocity. At x/L = 1/3 (line-x1), the profile is highly skewed: velocity is largest near one wall (the side of the first constriction) and small, even weakly negative, near the opposite wall, indicating the jet issuing from the first baffle gap and a region of reverse flow in the recirculation zone behind it. At x/L = 2/3 (line-x1_3), the profile has partially redeveloped but still shows a clear peak offset from the centerline together with a region of low/negative velocity, reflecting the wake of the upstream baffle and the influence of the next constriction. At x/L = 1 (line-x2_3), close to the last constriction, the profile is again strongly skewed with a pronounced high-velocity peak near one wall and negative velocity near the other, showing that the flow does not fully re-establish a symmetric channel profile between baffles because the baffles are spaced too closely for the wakes to decay. Overall, the streamwise velocity profiles alternate between jet-like (near each constriction) and wake-like with local reverse flow (behind each baffle), unlike the flat, symmetric profile at the inlet.
Total Pressure Drop

Figure 6. Area-weighted average total pressure at the inlet.

Figure 7. Area-weighted average total pressure at the outlet.
Location
Area-Weighted Avg. Total Pressure [Pa]
Inlet
2531.97
Outlet
240.93
Pressure Drop (ΔP)
2291.03
The total pressure drop along the channel is ΔP = 2531.97 − 240.93 ≈ 2291.03 Pa. Compared to a plain channel without baffles (or to the channel with only a cylinder obstruction from Geometry 1), this pressure drop is substantially larger. The baffles repeatedly force the flow through narrow constrictions and then release it into sudden expansions, generating strong flow separation and large recirculation zones behind each baffle, as discussed above. Each of these constriction/expansion cycles dissipates additional mechanical energy, so the cumulative pressure loss increases sharply with the number of baffles. This is the expected trade-off of using baffles: they promote strong local mixing and mass-transfer/heat-transfer enhancement at the cost of a much higher pressure drop (and hence higher pumping power) than an unobstructed or lightly obstructed channel.
