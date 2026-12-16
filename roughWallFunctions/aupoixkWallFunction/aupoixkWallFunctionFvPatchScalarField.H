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
    Foam::aupoixkWallFunctionFvPatchScalarField

Group
    grpWallFunctions

Description
    Rough-wall boundary condition for the turbulent kinetic energy, k, of
    Aupoix (2015), Eqs. (24) and (25), calibrated with the k-omega SST model
    to reproduce the roughness function of Nikuradse (default) or the
    Colebrook correlation (as represented by Grigson):

        \f[
            k_w = \frac{u_\tau^2}{\sqrt{\beta^*}}\max(0, k_0^+)
        \f]

    Nikuradse:
        \f[
            k_0^+ = \tanh\left[\left(\frac{\ln(k_s^+/30)}{\ln 8}
                + 0.5\left(1 - \tanh\frac{k_s^+}{100}\right)\right)
                \tanh\frac{k_s^+}{75}\right]
        \f]

    Colebrook:
        \f[
            k_0^+ = \tanh\left[\left(\frac{\ln(k_s^+/30)}{\ln 10}
                + 1 - \tanh\frac{k_s^+}{125}\right)
                \tanh\frac{k_s^+}{125}\right]
        \f]

    where

    \vartable
        k_s^+   | roughness Reynolds number, \f$k_s u_\tau / \nu\f$
        u_\tau  | friction velocity,
                \f$\sqrt{(\nu + \nu_t) |\partial U/\partial n|}\f$
        \beta^* | model coefficient (Cmu), 0.09
    \endvartable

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
    correlation), with the k-omega SST model. The Nikuradse correlation
    targets a roughness function written with kappa = 0.40; Grigson's
    representation of the Colebrook data uses kappa = 0.41.

Usage
    \table
        Property    | Description                     | Required | Default value
        kn          | equivalent sand-grain roughness | yes      |
        Cmu         | model coefficient (beta*)       | no       | 0.09
        kappa       | read and written, not used      | no       | 0.41
        E           | read and written, not used      | no       | 9.8
        correlation | Nikuradse or Colebrook          | no       | Nikuradse
    \endtable

    Example of the boundary condition specification:
    \verbatim
    <patchName>
    {
        type            aupoixkWallFunction;
        kn              9.9e-3;
        correlation     Nikuradse;
        value           $internalField;
    }
    \endverbatim

SeeAlso
    Foam::aupoixOmegaWallFunctionFvPatchScalarField

SourceFiles
    aupoixkWallFunctionFvPatchScalarField.C

\*---------------------------------------------------------------------------*/

#ifndef aupoixkWallFunctionFvPatchScalarField_H
#define aupoixkWallFunctionFvPatchScalarField_H

#include "fixedValueFvPatchField.H"
#include "wallFunctionCoefficients.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
             Class aupoixkWallFunctionFvPatchScalarField Declaration
\*---------------------------------------------------------------------------*/

class aupoixkWallFunctionFvPatchScalarField
:
    public fixedValueFvPatchField<scalar>
{
protected:

    // Protected data

    //- Nikuradse-equivalent sand-grain roughness height [m]
    scalar kn_;

    //- Roughness function: Nikuradse or Colebrook
    word correlation_;

    //- Wall-function coefficients
    wallFunctionCoefficients wallCoeffs_;


    // Protected Member Functions

        //- Dimensionless wall value as a function of ks+
        scalar wallValuePlus(const scalar knPlus) const;

        //- Write local wall function variables
        virtual void writeLocalEntries(Ostream&) const;


public:

    //- Runtime type information
    TypeName("aupoixkWallFunction");


    // Constructors

    //- Construct from patch and internal field
    aupoixkWallFunctionFvPatchScalarField
    (
        const fvPatch&,
        const DimensionedField<scalar, volMesh>&
    );

    //- Construct from patch, internal field and dictionary
    aupoixkWallFunctionFvPatchScalarField
    (
        const fvPatch&,
        const DimensionedField<scalar, volMesh>&,
        const dictionary&
    );

    //- Construct by mapping given
    // aupoixkWallFunctionFvPatchScalarField
    //  onto a new patch
    aupoixkWallFunctionFvPatchScalarField
    (
        const aupoixkWallFunctionFvPatchScalarField&,
        const fvPatch&,
        const DimensionedField<scalar, volMesh>&,
        const fvPatchFieldMapper&
    );

    //- Construct as copy
    aupoixkWallFunctionFvPatchScalarField
    (
        const aupoixkWallFunctionFvPatchScalarField&
    );

    //- Construct and return a clone
    virtual tmp<fvPatchScalarField> clone() const
    {
        return tmp<fvPatchScalarField>
        (
            new aupoixkWallFunctionFvPatchScalarField(*this)
        );
    }

    //- Construct as copy setting internal field reference
    aupoixkWallFunctionFvPatchScalarField
    (
        const aupoixkWallFunctionFvPatchScalarField&,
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
            new aupoixkWallFunctionFvPatchScalarField(*this, iF)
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
