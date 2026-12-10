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
    Foam::fuhrmanOmegaWallFunctionFvPatchScalarField

Group
    grpWallFunctions

Description
    This boundary condition provides a rough-wall function constraint on
    the specific dissipation rate, omega.  The values are computed using:

        \f[
            \omega_w = \frac{u_\tau^2}{\nu}\, S_R
        \f]

    where \f$u_\tau = \sqrt{(\nu + \nu_t) |\nabla U|}\f$ is the friction
    velocity and the non-dimensional roughness correction \f$S_R\f$ depends
    on the roughness Reynolds number \f$k_s^+ = k_s u_\tau / \nu\f$:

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
        Fuhrman, D.R., et al. (2010)
        rough-wall formulation for the specific dissipation rate
    \endverbatim

Usage
    \table
        Property | Description                                | Required | Default value
        kn       | Nikuradse-equivalent sand-grain roughness height | no   | 1e-6
        kr1      | empirical coefficient (hydraulically smooth regime) | no  | 200
        kr2      | empirical coefficient (fully rough regime)    | no       | 100
    \endtable

    Example of the boundary condition specification:
    \verbatim
    <patchName>
    {
        type            fuhrmanOmegaWallFunction;
        kn              9.9e-3;
        value           uniform 0;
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

class turbulenceModel;

/*---------------------------------------------------------------------------*\
             Class fuhrmanOmegaWallFunctionFvPatchScalarField Declaration
\*---------------------------------------------------------------------------*/

class fuhrmanOmegaWallFunctionFvPatchScalarField
:
    public fixedValueFvPatchField<scalar>
{
protected:

    // Protected data

        //- Tolerance used in weighted calculations
        static scalar tolerance_;

         //- kn coefficient (roughness)
        scalar kn_;

        //- kr1 empirical coefficient (smooth)
        scalar kr1_;

        //- kr2 empirical coefficient (rough)
        scalar kr2_;

        //- Local copy of turbulence omega field
        scalarField omega_;

        //- Initialised flag
        bool initialised_;

        //- Master patch ID
        label master_;


    // Protected Member Functions

        //- Check the type of the patch
        virtual void checkType();

        //- Write local wall function variables
        virtual void writeLocalEntries(Ostream&) const;

        //- Set the master patch - master is responsible for updating all
        //  wall function patches
        virtual void setMaster();

        //- Helper function to return non-const access to an omega patch
        virtual fuhrmanOmegaWallFunctionFvPatchScalarField& omegaPatch
        (
            const label patchi
        );

        //- Return non-const access to the master patch ID
        virtual label& master()
        {
            return master_;
        }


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

        // Access

            //- Return non-const access to the master's omega field
            scalarField& omega(bool init = false);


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
