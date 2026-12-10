/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | Copyright (C) 2011-2016 OpenFOAM Foundation
     \\/     M anipulation  |
-------------------------------------------------------------------------------
License
    This file is part of OpenFOAM.

    OpenFOAM is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    OpenFOAM is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with OpenFOAM.  If not, see <http://www.gnu.org/licenses/>.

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
        u_\tau | friction velocity, \f$\sqrt{(\nu + \nu_t) |\nabla U|}\f$
        C_\mu  | model coefficient (used for \f$\beta^*\f$), 0.09
    \endvartable

    Reference:
    \verbatim
        Knopp, T., Eisfeld, B. (2010)
        "A new extension for k-omega turbulence models to account
         for wall roughness"
        International Journal of Heat and Fluid Flow
    \endverbatim

Usage
    \table
        Property | Description                                | Required | Default value
        kn       | Nikuradse-equivalent sand-grain roughness height | no   | 1e-6
    \endtable

    Example of the boundary condition specification:
    \verbatim
    <patchName>
    {
        type            knoppkWallFunction;
        kn              9.9e-3;
        value           uniform 0;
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

class turbulenceModel;

/*---------------------------------------------------------------------------*\
             Class knoppkWallFunctionFvPatchScalarField Declaration
\*---------------------------------------------------------------------------*/

class knoppkWallFunctionFvPatchScalarField
:
    public fixedValueFvPatchField<scalar>
{
protected:

    // Protected data

    //- Tolerance used in weighted calculations
    static scalar tolerance_;

    //- kn coefficient (roughness)
    scalar kn_;

    //- Wall-function coefficients
    wallFunctionCoefficients wallCoeffs_;

    //- Initialised flag
    bool initialised_;


    // Protected Member Functions

        //- Check the type of the patch
        virtual void checkType();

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
