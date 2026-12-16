/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | Copyright (C) 2011-2016 OpenFOAM Foundation
     \\/     M anipulation  | Copyright (C) 2025-2026 CNRS, UGA, Grenoble INP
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
    Foam::knoppOmegaWallFunctionFvPatchScalarField

Group
    grpWallFunctions

Description
    This boundary condition provides a rough-wall function constraint on
    the specific dissipation rate, omega.  The values are computed using:

        \f[
            \omega_w = \min
            \left(
                \frac{u_\tau}{\sqrt{C_\mu}\,\kappa\,\tilde{d}_0},
                \frac{6 \nu}{\beta_1 y^2}
            \right)
        \f]

    where the modified hydrodynamic roughness \f$\tilde{d}_0\f$ is evaluated
    from the equivalent sand-grain roughness \f$k_s\f$ and the roughness
    Reynolds number \f$k_s^+ = k_s u_\tau / \nu\f$ as:

        \f[
            \tilde{d}_0 = 0.03 k_s
                \min\left(1, \left(\frac{k_s^+}{30}\right)^{2/3}\right)
                \min\left(1, \left(\frac{k_s^+}{45}\right)^{1/4}\right)
                \min\left(1, \left(\frac{k_s^+}{60}\right)^{1/4}\right)
        \f]

    with \f$u_\tau = \sqrt{(\nu + \nu_t) |\partial U/\partial n|}\f$
    the friction velocity,
    \f$y\f$ the distance to the wall, \f$\kappa\f$ the von Karman constant
    and \f$C_\mu\f$, \f$\beta_1\f$ the model coefficients.

    The viscous bound \f$6\nu/(\beta_1 y^2)\f$ is the smooth-wall solution
    evaluated at the first cell centre, the value OpenFOAM's
    omegaWallFunction uses for the first cell; it is not Menter's wall
    value \f$60\nu/(\beta_1 \Delta y^2)\f$.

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
        Cmu      | model coefficient (beta*)       | no       | 0.09
        kappa    | von Karman constant             | no       | 0.41
        beta1    | model coefficient               | no       | 0.075
        E        | read and written, not used      | no       | 9.8
    \endtable

    Example of the boundary condition specification:
    \verbatim
    <patchName>
    {
        type            knoppOmegaWallFunction;
        kn              9.9e-3;
        value           $internalField;
    }
    \endverbatim

SourceFiles
    knoppOmegaWallFunctionFvPatchScalarField.C

\*---------------------------------------------------------------------------*/

#ifndef knoppOmegaWallFunctionFvPatchScalarField_H
#define knoppOmegaWallFunctionFvPatchScalarField_H

#include "fixedValueFvPatchField.H"
#include "wallFunctionCoefficients.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
             Class knoppOmegaWallFunctionFvPatchScalarField Declaration
\*---------------------------------------------------------------------------*/

class knoppOmegaWallFunctionFvPatchScalarField
:
    public fixedValueFvPatchField<scalar>
{
protected:

    // Protected data

    //- Nikuradse-equivalent sand-grain roughness height [m]
    scalar kn_;

    //- beta1 coefficient, turbulence model closure constant
    scalar beta1_;

    //- Wall-function coefficients
    wallFunctionCoefficients wallCoeffs_;

    // Protected Member Functions

    //- Write local wall function variables
    virtual void writeLocalEntries(Ostream&) const;


public:

    //- Runtime type information
    TypeName("knoppOmegaWallFunction");


    // Constructors

    //- Construct from patch and internal field
    knoppOmegaWallFunctionFvPatchScalarField
    (
        const fvPatch&,
        const DimensionedField<scalar, volMesh>&
    );

    //- Construct from patch, internal field and dictionary
    knoppOmegaWallFunctionFvPatchScalarField
    (
        const fvPatch&,
        const DimensionedField<scalar, volMesh>&,
        const dictionary&
    );

    //- Construct by mapping given
    // knoppOmegaWallFunctionFvPatchScalarField
    //  onto a new patch
    knoppOmegaWallFunctionFvPatchScalarField
    (
        const knoppOmegaWallFunctionFvPatchScalarField&,
        const fvPatch&,
        const DimensionedField<scalar, volMesh>&,
        const fvPatchFieldMapper&
    );

    //- Construct as copy
    knoppOmegaWallFunctionFvPatchScalarField
    (
        const knoppOmegaWallFunctionFvPatchScalarField&
    );

    //- Construct and return a clone
    virtual tmp<fvPatchScalarField> clone() const
    {
        return tmp<fvPatchScalarField>
        (
            new knoppOmegaWallFunctionFvPatchScalarField(*this)
        );
    }

    //- Construct as copy setting internal field reference
    knoppOmegaWallFunctionFvPatchScalarField
    (
        const knoppOmegaWallFunctionFvPatchScalarField&,
        const DimensionedField<scalar, volMesh>&
    );

    //- Construct and return a clone setting internal field reference
    virtual tmp<fvPatchScalarField> clone
    (
        const DimensionedField<scalar, volMesh>& iF
    ) const
    {
        return tmp<fvPatchScalarField>
        (
            new knoppOmegaWallFunctionFvPatchScalarField(*this, iF)
        );
    }


    // Member functions

    // Evaluation functions

    //- Update the coefficients associated with the patch field
    virtual void updateCoeffs();


    // I-O

    //- Write
    virtual void write(Ostream&) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
