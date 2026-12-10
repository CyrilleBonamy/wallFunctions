/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | Copyright (C) 2026 LEGI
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
    Foam::aupoixOmegaWallFunctionFvPatchScalarField

Group
    grpWallFunctions

Description
    Rough-wall boundary condition for the specific dissipation rate, omega,
    of Aupoix (2015), Eqs. (24) and (25), calibrated with the k-omega SST
    model to reproduce the roughness function of Nikuradse (default) or
    the Colebrook correlation (as represented by Grigson):

        \f[
            \omega_w = \frac{u_\tau^2}{\nu}\omega_w^+
        \f]

    Nikuradse:
        \f[
            \omega_w^+ = \frac{400000}{k_s^{+4}}
                \left(\tanh\frac{10000}{3 k_s^{+3}}\right)^{-1}
              + \frac{70}{k_s^+}
                \left[1 - \exp\left(-\frac{k_s^+}{300}\right)\right]
        \f]

    Colebrook:
        \f[
            \omega_w^+ = \frac{300}{k_s^{+2}}
                \left(\tanh\frac{15}{4 k_s^+}\right)^{-1}
              + \frac{191}{k_s^+}
                \left[1 - \exp\left(-\frac{k_s^+}{250}\right)\right]
        \f]

    where

    \vartable
        k_s^+   | roughness Reynolds number, \f$k_s u_\tau / \nu\f$
        u_\tau  | friction velocity,
                \f$\sqrt{(\nu + \nu_t) |\partial U/\partial n|}\f$
    \endvartable

    The value does not depend on the first-cell distance: the near-wall
    grid must resolve the roughness sublayer (first cell centre at
    y+ ~ 1).

    Reference:
    \verbatim
        Aupoix, B. (2015)
        "Roughness corrections for the k-omega shear stress transport
         model: status and proposals"
        Journal of Fluids Engineering, 137(2), 021202
        doi:10.1115/1.4028122
    \endverbatim

    The wall values of k and omega are to be used together
    (aupoixkWallFunction and aupoixOmegaWallFunction, with the same kn and
    correlation), with the k-omega SST model. The correlations were
    calibrated with kappa = 0.40 and Cmu = 0.09.

Usage
    \table
        Property    | Description                     | Required | Default value
        kn          | equivalent sand-grain roughness | no       | 1e-6
        correlation | Nikuradse or Colebrook          | no       | Nikuradse
    \endtable

    Example of the boundary condition specification:
    \verbatim
    <patchName>
    {
        type            aupoixOmegaWallFunction;
        kn              9.9e-3;
        correlation     Nikuradse;
        value           $internalField;
    }
    \endverbatim

SeeAlso
    Foam::aupoixkWallFunctionFvPatchScalarField

SourceFiles
    aupoixOmegaWallFunctionFvPatchScalarField.C

\*---------------------------------------------------------------------------*/

#ifndef aupoixOmegaWallFunctionFvPatchScalarField_H
#define aupoixOmegaWallFunctionFvPatchScalarField_H

#include "fixedValueFvPatchField.H"
#include "wallFunctionCoefficients.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

class turbulenceModel;

/*---------------------------------------------------------------------------*\
             Class aupoixOmegaWallFunctionFvPatchScalarField Declaration
\*---------------------------------------------------------------------------*/

class aupoixOmegaWallFunctionFvPatchScalarField
:
    public fixedValueFvPatchField<scalar>
{
protected:

    // Protected data

    //- kn coefficient (roughness)
    scalar kn_;

    //- Roughness function: Nikuradse or Colebrook
    word correlation_;

    //- Wall-function coefficients
    wallFunctionCoefficients wallCoeffs_;


    // Protected Member Functions

        //- Dimensionless wall value as a function of ks+
        scalar wallValuePlus(const scalar knPlus) const;


        //- Check the type of the patch
        virtual void checkType();

        //- Write local wall function variables
        virtual void writeLocalEntries(Ostream&) const;


public:

    //- Runtime type information
    TypeName("aupoixOmegaWallFunction");


    // Constructors

    //- Construct from patch and internal field
    aupoixOmegaWallFunctionFvPatchScalarField
    (
        const fvPatch&,
        const DimensionedField<scalar, volMesh>&
    );

    //- Construct from patch, internal field and dictionary
    aupoixOmegaWallFunctionFvPatchScalarField
    (
        const fvPatch&,
        const DimensionedField<scalar, volMesh>&,
        const dictionary&
    );
    
    //- Construct by mapping given
    // aupoixOmegaWallFunctionFvPatchScalarField
    //  onto a new patch
    aupoixOmegaWallFunctionFvPatchScalarField
    (
        const aupoixOmegaWallFunctionFvPatchScalarField&,
        const fvPatch&,
        const DimensionedField<scalar, volMesh>&,
        const fvPatchFieldMapper&
    );

    //- Construct as copy
    aupoixOmegaWallFunctionFvPatchScalarField
    (
        const aupoixOmegaWallFunctionFvPatchScalarField&
    );

    //- Construct and return a clone
    virtual tmp<fvPatchScalarField> clone() const
    {
        return tmp<fvPatchScalarField>
            (
                new aupoixOmegaWallFunctionFvPatchScalarField(*this)
            );
    }

    //- Construct as copy setting internal field reference
    aupoixOmegaWallFunctionFvPatchScalarField
    (
        const aupoixOmegaWallFunctionFvPatchScalarField&,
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
                new aupoixOmegaWallFunctionFvPatchScalarField(*this, iF)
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
