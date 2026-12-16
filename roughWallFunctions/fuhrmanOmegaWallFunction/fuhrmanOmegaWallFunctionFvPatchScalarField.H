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
    Foam::fuhrmanOmegaWallFunctionFvPatchScalarField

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
            S_R = \left(\frac{k_{r1}}{k_s^+}\right)^2 \quad k_s^+ \le 5
        \f]

        \f[
            S_R = \frac{k_{r2}}{k_s^+}
                + \left(\left(\frac{k_{r1}}{k_s^+}\right)^2
                    - \frac{k_{r2}}{k_s^+}\right)
                  \exp\left(5 - k_s^+\right) \quad k_s^+ > 5
        \f]

    Reference:
    \verbatim
        Fuhrman, D.R., Dixen, M., Jacobsen, N.G. (2010)
        "Physically-consistent wall boundary conditions for the k-omega
         turbulence model", Journal of Hydraulic Research, 48(6), 793-800
        Wilcox, D.C. (2006) "Turbulence Modeling for CFD", 3rd edition
    \endverbatim

    kr2 is the rough-wall coefficient Kr: Wilcox (2006) suggests 100 (the
    default); Fuhrman et al. (2010) use 80 with k = 0 at the wall and 180
    with a zero-gradient condition on k (kqRWallFunction). Wilcox (2006,
    p. 208) gives Kr = 60 for the low-Reynolds-number (transitional)
    version of his k-omega model (see Williams & Fuhrman 2016, Coastal
    Engineering, doi:10.1016/j.coastaleng.2015.12.002).

Usage
    \table
        Property | Description                     | Required | Default value
        kn       | equivalent sand-grain roughness | yes      |
        kr1      | coefficient, smooth regime      | no       | 200
        kr2      | coefficient, fully rough regime | no       | 100
    \endtable

    Example of the boundary condition specification:
    \verbatim
    <patchName>
    {
        type            fuhrmanOmegaWallFunction;
        kn              9.9e-3;
        value           $internalField;
    }
    \endverbatim

SourceFiles
    fuhrmanOmegaWallFunctionFvPatchScalarField.C

\*---------------------------------------------------------------------------*/

#ifndef fuhrmanOmegaWallFunctionFvPatchScalarField_H
#define fuhrmanOmegaWallFunctionFvPatchScalarField_H

#include "fixedValueFvPatchField.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
             Class fuhrmanOmegaWallFunctionFvPatchScalarField Declaration
\*---------------------------------------------------------------------------*/

class fuhrmanOmegaWallFunctionFvPatchScalarField
:
    public fixedValueFvPatchField<scalar>
{
protected:

    // Protected data

        //- Nikuradse-equivalent sand-grain roughness height [m]
        scalar kn_;

        //- kr1 empirical coefficient (hydraulically smooth regime)
        scalar kr1_;

        //- kr2 empirical coefficient (fully rough regime)
        scalar kr2_;


    // Protected Member Functions

        //- Write local wall function variables
        virtual void writeLocalEntries(Ostream&) const;


public:

    //- Runtime type information
    TypeName("fuhrmanOmegaWallFunction");


    // Constructors

        //- Construct from patch and internal field
        fuhrmanOmegaWallFunctionFvPatchScalarField
        (
            const fvPatch&,
            const DimensionedField<scalar, volMesh>&
        );

        //- Construct from patch, internal field and dictionary
        fuhrmanOmegaWallFunctionFvPatchScalarField
        (
            const fvPatch&,
            const DimensionedField<scalar, volMesh>&,
            const dictionary&
        );

        //- Construct by mapping given
        // fuhrmanOmegaWallFunctionFvPatchScalarField
        //  onto a new patch
        fuhrmanOmegaWallFunctionFvPatchScalarField
        (
            const fuhrmanOmegaWallFunctionFvPatchScalarField&,
            const fvPatch&,
            const DimensionedField<scalar, volMesh>&,
            const fvPatchFieldMapper&
        );

        //- Construct as copy
        fuhrmanOmegaWallFunctionFvPatchScalarField
        (
            const fuhrmanOmegaWallFunctionFvPatchScalarField&
        );

        //- Construct and return a clone
        virtual tmp<fvPatchScalarField> clone() const
        {
            return tmp<fvPatchScalarField>
            (
                new fuhrmanOmegaWallFunctionFvPatchScalarField(*this)
            );
        }

        //- Construct as copy setting internal field reference
        fuhrmanOmegaWallFunctionFvPatchScalarField
        (
            const fuhrmanOmegaWallFunctionFvPatchScalarField&,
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
                new fuhrmanOmegaWallFunctionFvPatchScalarField(*this, iF)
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
