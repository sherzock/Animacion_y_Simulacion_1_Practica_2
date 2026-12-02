# Rigid-Body Constraints — Symplectic, Implicit & Constrained Integration in Unity

A small **rigid-body physics engine written from scratch in C#** inside Unity (it does not use Unity's built-in physics). It simulates rigid bodies linked by **point (ball-joint) constraints** and compares three ways of integrating them.

Built as a course project for the MSc in Computer Graphics, Games & VR (URJC). The derivations of the constraint Jacobians are in [`DerivadasRestricciones-1.pdf`](DerivadasRestricciones-1.pdf); the assignment brief is in [`Practica2.pdf`](Practica2.pdf).


## Integration methods
Selectable from the `PhysicsManager` inspector:

| Method | How constraints are enforced |
|---|---|
| **Symplectic Euler** | Constraints act as stiff **penalty springs**: the force is −k·C, mapped to linear force and torque through the skew-symmetric matrix of each lever arm. |
| **Implicit (backward) Euler** | Same penalty forces, but the velocity update solves (I − h·M⁻¹·∂F/∂v − h²·M⁻¹·∂F/∂x)·v' = b using the analytic **force Jacobians**. It stays stable at stiffness values that make the explicit integrator blow up. |
| **Symplectic + hard constraints** | Builds the constraint Jacobian **J**, solves (J·M⁻¹·Jᵀ)·λ = rhs for the Lagrange multipliers and applies Δv = M⁻¹·Jᵀ·λ, so the joints hold exactly instead of approximately. |

Each rigid body has 6 DoFs (position plus rotation), with a world-space inertia tensor. Fixed bodies are handled by masking their rows and columns in the global matrices.

## Running
Open `Restricciones/Restricciones` with **Unity 6 (6000.0.66f2)** and load the `Exercise1` scene. Linear algebra uses **MathNet.Numerics** (included via NuGet).

## Code
`Assets/Source/P1/`: `PhysicsManager.cs` (integrators), `RigidBody.cs`, `PointConstraint.cs` (constraint, Jacobians, penalty forces), `ISimulable.cs`, `IConstraint.cs`, `Utils.cs`

## Tech
C# · Unity 6 · MathNet.Numerics
