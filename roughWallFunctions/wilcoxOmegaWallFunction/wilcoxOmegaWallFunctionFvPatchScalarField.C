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

\*---------------------------------------------------------------------------*/

#include "wilcoxOmegaWallFunctionFvPatchScalarField.H"
#include "fvPatchFieldMapper.H"
#include "volFields.H"
#include "roughWallFunctionTools.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * Protected Member Functions  * * * * * * * * * * * //

void wilcoxOmegaWallFunctionFvPatchScalarField::writeLocalEntries(Ostream& os)
const
{
    os.writeEntry("kn", kn_);
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

wilcoxOmegaWallFunctionFvPatchScalarField::
wilcoxOmegaWallFunctionFvPatchScalarField
(
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF
)
:
    fixedValueFvPatchField<scalar>(p, iF),
    kn_(1e-6)
{
    roughWall::checkWallPatch(patch());
}


wilcoxOmegaWallFunctionFvPatchScalarField::
wilcoxOmegaWallFunctionFvPatchScalarField
(
    const wilcoxOmegaWallFunctionFvPatchScalarField& ptf,
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const fvPatchFieldMapper& mapper
)
:
    fixedValueFvPatchField<scalar>(ptf, p, iF, mapper),
    kn_(ptf.kn_)
{
    roughWall::checkWallPatch(patch());
}


wilcoxOmegaWallFunctionFvPatchScalarField::
wilcoxOmegaWallFunctionFvPatchScalarField
(
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const dictionary& dict
)
:
    fixedValueFvPatchField<scalar>(p, iF, dict),
    kn_(roughWall::readKn(dict))
{
    roughWall::checkWallPatch(patch());

    // apply zero-gradient condition on start-up
    this->operator==(patchInternalField());
}


wilcoxOmegaWallFunctionFvPatchScalarField::
wilcoxOmegaWallFunctionFvPatchScalarField
(
    const wilcoxOmegaWallFunctionFvPatchScalarField& owfpsf
)
:
    wilcoxOmegaWallFunctionFvPatchScalarField(owfpsf, owfpsf.internalField())
{}


wilcoxOmegaWallFunctionFvPatchScalarField::
wilcoxOmegaWallFunctionFvPatchScalarField
(
    const wilcoxOmegaWallFunctionFvPatchScalarField& owfpsf,
    const DimensionedField<scalar, volMesh>& iF
)
:
    fixedValueFvPatchField<scalar>(owfpsf, iF),
    kn_(owfpsf.kn_)
{
    roughWall::checkWallPatch(patch());
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void wilcoxOmegaWallFunctionFvPatchScalarField::updateCoeffs()
{
    if (updated())
    {
        return;
    }

    const turbulenceModel& turbModel = roughWall::turbulence(*this);

    scalarField newOmegaValues(this->patchInternalField());

    const label patchi = patch().index();

    const tmp<scalarField> tnuw = turbModel.nu(patchi);
    const scalarField& nuw = tnuw();

    // friction velocity
    const tmp<scalarField> tutauw =
        roughWall::frictionVelocity(turbModel, patchi);
    const scalarField& utauw = tutauw();

    // The roughness Reynolds number is floored because both branches of
    // S_R divide by it; the two correlations diverge as ks+ -> 0, so the
    // floor only keeps the value finite for kn = 0 (smooth wall).
    const scalar knplusMin = 1e-6;

    // Set omega
    forAll(utauw, facei)
    {
        const scalar utau = utauw[facei];
        const scalar knplus = max(kn_*utau/nuw[facei], knplusMin);
        const scalar SR =
            knplus <= 25 ? sqr(50/knplus) : 100/knplus;

        newOmegaValues[facei] = sqr(utau)*SR/nuw[facei];
    }
    this->operator==(newOmegaValues);

    fixedValueFvPatchField<scalar>::updateCoeffs();
}


void wilcoxOmegaWallFunctionFvPatchScalarField::write(Ostream& os) const
{
    fvPatchField<scalar>::write(os);
    writeLocalEntries(os);
    fvPatchField<scalar>::writeValueEntry(os);
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

makePatchTypeField
(
    fvPatchScalarField,
    wilcoxOmegaWallFunctionFvPatchScalarField
);

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //
