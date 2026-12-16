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
    Foam::knoppkWallFunctionFvPatchScalarField

Group
    grpWallFunctions

Description
    This boundary condition provides a rough-wall function constraint on
    turbulent kinetic energy, k.  The values are computed using:

        \f[
            k_w = \min\left(1, \frac{k_s^+}{90}\right)
                  \frac{u_\tau^2}{\sqrt{C_\mu}}
        \f]

    where

    \vartable
        k_s^+  | roughness Reynolds number, \f$k_s u_\tau / \nu\f$
        u_\tau | friction velocity,
                 \f$\sqrt{(\nu + \nu_t) |\partial U/\partial n|}\f$
        C_\mu  | model coefficient (used for \f$\beta^*\f$), 0.09
    \endvartable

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
        kappa    | read and written, not used      | no       | 0.41
        E        | read and written, not used      | no       | 9.8
    \endtable

    Example of the boundary condition specification:
    \verbatim
    <patchName>
    {
        type            knoppkWallFunction;
        kn              9.9e-3;
        value           $internalField;
    }
    \endverbatim

SourceFiles
    knoppkWallFunctionFvPatchScalarField.C

\*---------------------------------------------------------------------------*/

#ifndef knoppkWallFunctionFvPatchScalarField_H
#define knoppkWallFunctionFvPatchScalarField_H

#include "fixedValueFvPatchField.H"
#include "wallFunctionCoefficients.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
             Class knoppkWallFunctionFvPatchScalarField Declaration
\*---------------------------------------------------------------------------*/

class knoppkWallFunctionFvPatchScalarField
:
    public fixedValueFvPatchField<scalar>
{
protected:

    // Protected data

    //- Nikuradse-equivalent sand-grain roughness height [m]
    scalar kn_;

    //- Wall-function coefficients
    wallFunctionCoefficients wallCoeffs_;


    // Protected Member Functions

        //- Write local wall function variables
        virtual void writeLocalEntries(Ostream&) const;


public:

    //- Runtime type information
    TypeName("knoppkWallFunction");


    // Constructors

    //- Construct from patch and internal field
    knoppkWallFunctionFvPatchScalarField
    (
        const fvPatch&,
        const DimensionedField<scalar, volMesh>&
    );

    //- Construct from patch, internal field and dictionary
    knoppkWallFunctionFvPatchScalarField
    (
        const fvPatch&,
        const DimensionedField<scalar, volMesh>&,
        const dictionary&
    );

    //- Construct by mapping given
    // knoppkWallFunctionFvPatchScalarField
    //  onto a new patch
    knoppkWallFunctionFvPatchScalarField
    (
        const knoppkWallFunctionFvPatchScalarField&,
        const fvPatch&,
        const DimensionedField<scalar, volMesh>&,
        const fvPatchFieldMapper&
    );

    //- Construct as copy
    knoppkWallFunctionFvPatchScalarField
    (
        const knoppkWallFunctionFvPatchScalarField&
    );

    //- Construct and return a clone
    virtual tmp<fvPatchScalarField> clone() const
    {
        return tmp<fvPatchScalarField>
        (
            new knoppkWallFunctionFvPatchScalarField(*this)
        );
    }

    //- Construct as copy setting internal field reference
    knoppkWallFunctionFvPatchScalarField
    (
        const knoppkWallFunctionFvPatchScalarField&,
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
            new knoppkWallFunctionFvPatchScalarField(*this, iF)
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
