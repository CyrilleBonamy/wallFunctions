/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | Copyright (C) 2026 CNRS, UGA, Grenoble INP
     \\/     M anipulation  |
-------------------------------------------------------------------------------
License
    This file is part of roughWallFunctions, a library of rough-wall
    boundary conditions for OpenFOAM.

    roughWallFunctions is free software: you can redistribute it and/or
    modify it under the terms of the GNU General Public License as
    published by the Free Software Foundation, either version 3 of the
    License, or (at your option) any later version.

    roughWallFunctions is distributed in the hope that it will be useful,
    but WITHOUT ANY WARRANTY; without even the implied warranty of
    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
    General Public License for more details.

    You should have received a copy of the GNU General Public License
    along with roughWallFunctions.  If not, see
    <http://www.gnu.org/licenses/>.

Class
    Foam::roughOmegaWallFunctionFvPatchScalarField

Group
    grpWallFunctions

Description
    High-Reynolds-number rough-wall function for the specific dissipation
    rate, omega, intended for grids whose first cell centre lies in the
    logarithmic layer (y+ > yPlusLam).

    It is the standard omegaWallFunction, of which it keeps the blending
    options and the treatment of the first cell (omega and the production
    G are set in the wall-adjacent cells), with the logarithmic
    contributions written for the rough-wall log layer
    \f$u/u_\tau = \kappa^{-1}\ln[(y + \tilde{d}_0)/\tilde{d}_0]\f$:

        \f[
            \omega_{log} = \frac{\sqrt{k}}{C_\mu^{1/4}\kappa(y + \tilde{d}_0)},
            \qquad
            G = (\nu + \nu_t)\left|\frac{\partial U}{\partial n}\right|
                \frac{C_\mu^{1/4}\sqrt{k}}{\kappa(y + \tilde{d}_0)}
        \f]

    where \f$y\f$ is the distance from the wall to the first cell centre and
    \f$\tilde{d}_0\f$ the modified hydrodynamic roughness of Knopp et al.
    (2009):

        \f[
            \tilde{d}_0 = 0.03 k_s
                \min\left(1, \left(\frac{k_s^+}{30}\right)^{2/3}\right)
                \min\left(1, \left(\frac{k_s^+}{45}\right)^{1/4}\right)
                \min\left(1, \left(\frac{k_s^+}{60}\right)^{1/4}\right),
            \qquad
            k_s^+ = \frac{k_s C_\mu^{1/4}\sqrt{k}}{\nu}
        \f]

    The viscous contribution \f$6\nu/(\beta_1 y^2)\f$ is unchanged. For
    \f$k_s \to 0\f$ the condition reduces to omegaWallFunction.

    Use it with nutkRoughWallFunction for nut and kqRWallFunction for k.
    With E = 9.8, Cs = 0.33 makes the fully rough log law of
    nutkRoughWallFunction, \f$u^+ = \kappa^{-1}\ln(E y^+/(C_s k_s^+))\f$,
    match Nikuradse's \f$y_0 = k_s/30\f$; Cs = 0.29 would match
    \f$\tilde{d}_0 = 0.03 k_s\f$ exactly (the two differ by 0.27 in u+).

    Reference:
    \verbatim
        Knopp, T., Eisfeld, B., Bartolome Calvo, J. (2009)
        "A new extension for k-omega turbulence models to account
         for wall roughness"
        International Journal of Heat and Fluid Flow, 30(1), 54-65
    \endverbatim

Usage
    \table
        Property | Description                     | Required | Default value
        kn       | equivalent sand-grain roughness | yes      |
        blending | as omegaWallFunction            | no       | binomial
        n        | as omegaWallFunction            | no       | 2
        beta1    | as omegaWallFunction            | no       | 0.075
        Cmu      | as omegaWallFunction            | no       | 0.09
        kappa    | as omegaWallFunction            | no       | 0.41
        E        | as omegaWallFunction            | no       | 9.8
    \endtable

    Example of the boundary condition specification:
    \verbatim
    <patchName>
    {
        type            roughOmegaWallFunction;
        kn              9.9e-3;
        value           $internalField;
    }
    \endverbatim

SeeAlso
    Foam::omegaWallFunctionFvPatchScalarField
    Foam::nutkRoughWallFunctionFvPatchScalarField

SourceFiles
    roughOmegaWallFunctionFvPatchScalarField.C

\*---------------------------------------------------------------------------*/

#ifndef roughOmegaWallFunctionFvPatchScalarField_H
#define roughOmegaWallFunctionFvPatchScalarField_H

#include "omegaWallFunctionFvPatchScalarField.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
          Class roughOmegaWallFunctionFvPatchScalarField Declaration
\*---------------------------------------------------------------------------*/

class roughOmegaWallFunctionFvPatchScalarField
:
    public omegaWallFunctionFvPatchScalarField
{
    // Private Classes

        //- Access to the blending options, which omegaWallFunction holds
        //- as a private base; read from the same entries and defaults
        class blending
        :
            public ::Foam::wallFunctionBlenders
        {
        public:

            using ::Foam::wallFunctionBlenders::blenderType;
            using ::Foam::wallFunctionBlenders::blender_;
            using ::Foam::wallFunctionBlenders::n_;

            blending()
            :
                ::Foam::wallFunctionBlenders()
            {}

            explicit blending(const dictionary& dict)
            :
                ::Foam::wallFunctionBlenders(dict, BINOMIAL, scalar(2))
            {}
        };


    // Private Data

        //- Nikuradse-equivalent sand-grain roughness height [m]
        scalar kn_;

        //- Blending between viscous and logarithmic contributions
        blending blending_;


protected:

    // Protected Member Functions

        //- Calculate omega and G in the wall-adjacent cells
        virtual void calculate
        (
            const turbulenceModel& turbulence,
            const List<scalar>& cornerWeights,
            const fvPatch& patch,
            scalarField& G,
            scalarField& omega
        );


public:

    //- Runtime type information
    TypeName("roughOmegaWallFunction");


    // Constructors

        //- Construct from patch and internal field
        roughOmegaWallFunctionFvPatchScalarField
        (
            const fvPatch&,
            const DimensionedField<scalar, volMesh>&
        );

        //- Construct from patch, internal field and dictionary
        roughOmegaWallFunctionFvPatchScalarField
        (
            const fvPatch&,
            const DimensionedField<scalar, volMesh>&,
            const dictionary&
        );

        //- Construct by mapping onto a new patch
        roughOmegaWallFunctionFvPatchScalarField
        (
            const roughOmegaWallFunctionFvPatchScalarField&,
            const fvPatch&,
            const DimensionedField<scalar, volMesh>&,
            const fvPatchFieldMapper&
        );

        //- Construct as copy setting internal field reference
        roughOmegaWallFunctionFvPatchScalarField
        (
            const roughOmegaWallFunctionFvPatchScalarField&,
            const DimensionedField<scalar, volMesh>&
        );

        //- Return a clone
        virtual tmp<fvPatchField<scalar>> clone() const
        {
            return fvPatchField<scalar>::Clone(*this, this->internalField());
        }

        //- Clone with an internal field reference
        virtual tmp<fvPatchField<scalar>> clone
        (
            const DimensionedField<scalar, volMesh>& iF
        ) const
        {
            return fvPatchField<scalar>::Clone(*this, iF);
        }


    // Member Functions

        //- Write
        virtual void write(Ostream&) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
