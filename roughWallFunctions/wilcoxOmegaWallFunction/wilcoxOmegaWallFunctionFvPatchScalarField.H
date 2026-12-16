/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | Copyright (C) 2011-2016 OpenFOAM Foundation
     \\/     M anipulation  | Copyright (C) 2021-2026 CNRS, UGA, Grenoble INP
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
    Foam::wilcoxOmegaWallFunctionFvPatchScalarField

Group
    grpWallFunctions

Description
    This boundary condition provides a rough-wall function constraint on
    the specific dissipation rate, omega.  The values are computed using:

        \f[
            \omega_w = \frac{u_\tau^2}{\nu}\, S_R
        \f]

    where \f$u_\tau = \sqrt{(\nu + \nu_t) |\partial U/\partial n|}\f$
    is the friction velocity and the non-dimensional roughness correction
    \f$S_R\f$ depends on the roughness Reynolds number
    \f$k_s^+ = k_s u_\tau / \nu\f$:

        \f[
            S_R = \left(\frac{50}{k_s^+}\right)^2 \quad k_s^+ \le 25
        \f]

        \f[
            S_R = \frac{100}{k_s^+}               \quad k_s^+ > 25
        \f]

    Reference:
    \verbatim
        Wilcox, D.C. (1998)
        "Turbulence Modeling for CFD", 2nd edition, DCW Industries
        (see Eq. 7 of Knopp et al. 2009, IJHFF 30(1), 54-65; modified in
        the 3rd edition, 2006, see fuhrmanOmegaWallFunction)
    \endverbatim

Usage
    \table
        Property | Description                     | Required | Default value
        kn       | equivalent sand-grain roughness | yes      |
    \endtable

    Example of the boundary condition specification:
    \verbatim
    <patchName>
    {
        type            wilcoxOmegaWallFunction;
        kn              9.9e-3;
        value           $internalField;
    }
    \endverbatim

SourceFiles
    wilcoxOmegaWallFunctionFvPatchScalarField.C

\*---------------------------------------------------------------------------*/

#ifndef wilcoxOmegaWallFunctionFvPatchScalarField_H
#define wilcoxOmegaWallFunctionFvPatchScalarField_H

#include "fixedValueFvPatchField.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
             Class wilcoxOmegaWallFunctionFvPatchScalarField Declaration
\*---------------------------------------------------------------------------*/

class wilcoxOmegaWallFunctionFvPatchScalarField
:
    public fixedValueFvPatchField<scalar>
{
protected:

    // Protected data

        //- Nikuradse-equivalent sand-grain roughness height [m]
        scalar kn_;

    // Protected Member Functions

        //- Write local wall function variables
        virtual void writeLocalEntries(Ostream&) const;


public:

    //- Runtime type information
    TypeName("wilcoxOmegaWallFunction");


    // Constructors

        //- Construct from patch and internal field
        wilcoxOmegaWallFunctionFvPatchScalarField
        (
            const fvPatch&,
            const DimensionedField<scalar, volMesh>&
        );

        //- Construct from patch, internal field and dictionary
        wilcoxOmegaWallFunctionFvPatchScalarField
        (
            const fvPatch&,
            const DimensionedField<scalar, volMesh>&,
            const dictionary&
        );

        //- Construct by mapping given
        // wilcoxOmegaWallFunctionFvPatchScalarField
        //  onto a new patch
        wilcoxOmegaWallFunctionFvPatchScalarField
        (
            const wilcoxOmegaWallFunctionFvPatchScalarField&,
            const fvPatch&,
            const DimensionedField<scalar, volMesh>&,
            const fvPatchFieldMapper&
        );

        //- Construct as copy
        wilcoxOmegaWallFunctionFvPatchScalarField
        (
            const wilcoxOmegaWallFunctionFvPatchScalarField&
        );

        //- Construct and return a clone
        virtual tmp<fvPatchScalarField> clone() const
        {
            return tmp<fvPatchScalarField>
            (
                new wilcoxOmegaWallFunctionFvPatchScalarField(*this)
            );
        }

        //- Construct as copy setting internal field reference
        wilcoxOmegaWallFunctionFvPatchScalarField
        (
            const wilcoxOmegaWallFunctionFvPatchScalarField&,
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
                new wilcoxOmegaWallFunctionFvPatchScalarField(*this, iF)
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
