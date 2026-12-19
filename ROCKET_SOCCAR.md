# The `rocket-soccar` branch

Avian v0.8.0 (tag `v0.8.0`, a693f2b) with the patches rocket-soccar, a
car-soccer game, needs to match RocketSim (Bullet 3.24) physics. The game
depends on a pinned commit of this branch. `main` follows upstream.

## Patches, oldest first

Fixes and opt-in features that could go upstream come first; changes
that only make sense for matching Bullet come after (scope
`rocket-soccar`). Each commit message says what changed and why.

1. `fix: recycled contacts update their normal speed` — upstream bug.
   Contact recycling kept a contact's `normal_speed` from the frame it
   was made; restitution reads it, so a resting body re-bounced at its
   first landing speed whenever the restitution threshold was below it.
2. `feat: NoGyroscopicMotion` — opt-in marker to turn gyroscopic motion
   off per body (Avian has a TODO asking whether it should be opt-in).
3. `feat(rocket-soccar): friction as Bullet's` — one friction direction
   from the contact point's velocity, Bullet's fallback direction. Also
   fixes an upstream bug: a body moving straight into a contact got a
   friction direction made of rounding error along the normal, and no
   friction that frame.
4. `feat(rocket-soccar): a friction pass after restitution` — Bullet's
   friction limit includes the bounce.
5. `feat(rocket-soccar): Bullet's split impulse, opt-in` —
   `SolverConfig::split_impulse`.
6. `feat(rocket-soccar): contacts still apart stop the approach, opt-in` —
   `SolverConfig::speculative_contacts: false`, RocketSim's change to
   Bullet's contact solve.
7. `feat(rocket-soccar): Bullet's iterative contact solve, opt-in` —
   `SolverConfig::bullet_iterations`: sweeps of every normal, its target
   the bounce worked out up front, then every friction.
8. `feat(rocket-soccar): a body bounces on one contact made of many` —
   `ContactManifold::special`, set by a collision hook. Special points
   only push overlap out; the dynamic body bounces and slides on one
   contact made of all of them: their normals averaged and normalized, at
   their average distance from its centre, solved last, the other body
   taken as static. Rocket League's ball against its arena does this
   (measured from recordings of the game).

## Moving to a new Avian release

    git fetch upstream --tags
    git rebase --onto <new tag> v0.8.0 rocket-soccar

Drop any patch upstream has taken (or that a new feature replaces), fix
conflicts, update the base named above, and point the game at the new
commit. The game's physics specs (`physics-tests/` there) say whether
anything changed.
