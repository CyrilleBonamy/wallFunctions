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
    Foam::leeOmegaWallFunctionFvPatchScalarField

Group
    grpWallFunctions

Description
    This boundary condition provides a rough-wall function constraint on
    the specific dissipation rate, omega.  The values are computed using:

        \f[
            \omega_w = \min
            \left(
                \frac{u_\tau\, \ln\left(1 + y/\tilde{d}_0\right)}
                     {\sqrt{C_\mu}\,\kappa\,y},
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

    The first term is Eq. (14) of Lee (2018), i.e. the average over
    \f$[0, y]\f$ of the rough log-layer solution
    \f$u_\tau/(\sqrt{C_\mu}\kappa(y + \tilde{d}_0))\f$. It tends to the
    Knopp et al. (2009) wall value when \f$y \to 0\f$. Eq. (15) of the
    paper prints \f$\tilde{d}_0\f$ instead of \f$y\f$ in its denominator,
    which is a misprint (it would not reduce to the Knopp value).

    Here \f$u_\tau = \sqrt{(\nu + \nu_t) |\partial U/\partial n|}\f$
    is the friction velocity, \f$y\f$ the distance from the wall to the
    first cell centre, \f$\kappa\f$ the von Karman constant and
    \f$C_\mu\f$, \f$\beta_1\f$ the model coefficients.

    The viscous bound \f$6\nu/(\beta_1 y^2)\f$ is the smooth-wall solution
    evaluated at the first cell centre, the value OpenFOAM's
    omegaWallFunction uses for the first cell; it is not Menter's wall
    value \f$60\nu/(\beta_1 \Delta y^2)\f$.

    Reference:
    \verbatim
        Lee, C.-H. (2018)
        "Rough boundary treatment method for the shear-stress transport
         k-omega model"
        Engineering Applications of Computational Fluid Mechanics,
        12(1), 261-269, doi:10.1080/19942060.2017.1410497
        see also Knopp, T., Eisfeld, B., Bartolome Calvo, J. (2009)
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
        type            leeOmegaWallFunction;
        kn              9.9e-3;
        value           $internalField;
    }
    \endverbatim

SourceFiles
    leeOmegaWallFunctionFvPatchScalarField.C

\*---------------------------------------------------------------------------*/

#ifndef leeOmegaWallFunctionFvPatchScalarField_H
#define leeOmegaWallFunctionFvPatchScalarField_H

#include "fixedValueFvPatchField.H"
#include "wallFunctionCoefficients.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
             Class leeOmegaWallFunctionFvPatchScalarField Declaration
\*---------------------------------------------------------------------------*/

class leeOmegaWallFunctionFvPatchScalarField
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
    TypeName("leeOmegaWallFunction");


    // Constructors

    //- Construct from patch and internal field
    leeOmegaWallFunctionFvPatchScalarField
    (
        const fvPatch&,
        const DimensionedField<scalar, volMesh>&
    );

    //- Construct from patch, internal field and dictionary
    leeOmegaWallFunctionFvPatchScalarField
    (
        const fvPatch&,
        const DimensionedField<scalar, volMesh>&,
        const dictionary&
    );

    //- Construct by mapping given
    // leeOmegaWallFunctionFvPatchScalarField
    //  onto a new patch
    leeOmegaWallFunctionFvPatchScalarField
    (
        const leeOmegaWallFunctionFvPatchScalarField&,
        const fvPatch&,
        const DimensionedField<scalar, volMesh>&,
        const fvPatchFieldMapper&
    );

    //- Construct as copy
    leeOmegaWallFunctionFvPatchScalarField
    (
        const leeOmegaWallFunctionFvPatchScalarField&
    );

    //- Construct and return a clone
    virtual tmp<fvPatchScalarField> clone() const
    {
        return tmp<fvPatchScalarField>
        (
            new leeOmegaWallFunctionFvPatchScalarField(*this)
        );
    }

    //- Construct as copy setting internal field reference
    leeOmegaWallFunctionFvPatchScalarField
    (
        const leeOmegaWallFunctionFvPatchScalarField&,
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
            new leeOmegaWallFunctionFvPatchScalarField(*this, iF)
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
