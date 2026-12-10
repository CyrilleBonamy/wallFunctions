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

\*---------------------------------------------------------------------------*/

#include "aupoixOmegaWallFunctionFvPatchScalarField.H"
#include "turbulenceModel.H"
#include "fvPatchFieldMapper.H"
#include "fvMatrix.H"
#include "volFields.H"
#include "wallFvPatch.H"
#include "nutkWallFunctionFvPatchScalarField.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * Protected Member Functions  * * * * * * * * * * * //

void aupoixOmegaWallFunctionFvPatchScalarField::checkType()
{
    if (not isA<wallFvPatch>(patch()))
    {
        FatalErrorInFunction
            << "Invalid wall function specification" << nl
            << "    Patch type for patch " << patch().name()
            << " must be wall" << nl
            << "    Current patch type is " << patch().type() << nl << endl
            << abort(FatalError);
    }
}

void aupoixOmegaWallFunctionFvPatchScalarField::writeLocalEntries(Ostream& os)
const
{
    os.writeEntry("kn", kn_);
    os.writeEntry("correlation", correlation_);
}


scalar aupoixOmegaWallFunctionFvPatchScalarField::wallValuePlus
(
    const scalar knPlus
) const
{
    // Aupoix (2015), Eq. (24) (Nikuradse) or Eq. (25) (Colebrook).
    // The first term tends to the smooth-wall value for ks+ -> 0; ks+ is
    // bounded below to keep it finite.
    const scalar ksP = max(knPlus, 1e-3);

    if (correlation_ == "Nikuradse")
    {
        return 400000/pow4(ksP)/tanh(10000/(3*pow3(ksP)))
          + 70/ksP*(1 - exp(-ksP/300));
    }

    return 300/sqr(ksP)/tanh(15/(4*ksP))
      + 191/ksP*(1 - exp(-ksP/250));
}

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

aupoixOmegaWallFunctionFvPatchScalarField::
aupoixOmegaWallFunctionFvPatchScalarField
(
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF
)
:
    fixedValueFvPatchField<scalar>(p, iF),
    kn_(1e-6),
    correlation_("Nikuradse"),
    wallCoeffs_()
{
    checkType();
}


aupoixOmegaWallFunctionFvPatchScalarField::
aupoixOmegaWallFunctionFvPatchScalarField
(
    const aupoixOmegaWallFunctionFvPatchScalarField& ptf,
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const fvPatchFieldMapper& mapper
)
:
    fixedValueFvPatchField<scalar>(ptf, p, iF, mapper),
    kn_(ptf.kn_),
    correlation_(ptf.correlation_),
    wallCoeffs_(ptf.wallCoeffs_)
{
    checkType();
}


aupoixOmegaWallFunctionFvPatchScalarField::
aupoixOmegaWallFunctionFvPatchScalarField
(
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const dictionary& dict
)
:
    fixedValueFvPatchField<scalar>(p, iF, dict),
    kn_(dict.getOrDefault<scalar>("kn", 1e-6)),
    correlation_(dict.getOrDefault<word>("correlation", "Nikuradse")),
    wallCoeffs_(dict)
{
    if (correlation_ != "Nikuradse" && correlation_ != "Colebrook")
    {
        FatalIOErrorInFunction(dict)
            << "Unknown correlation " << correlation_ << nl
            << "    Valid correlations: (Nikuradse Colebrook)" << nl
            << exit(FatalIOError);
    }

    if (kn_ < 0)
    {
        FatalErrorInFunction
            << "Roughness height kn must be positive, current value: " << kn_
            << nl
            << abort(FatalError);
    }

    checkType();

    // apply zero-gradient condition on start-up
    this->operator==(patchInternalField());
}


aupoixOmegaWallFunctionFvPatchScalarField::
aupoixOmegaWallFunctionFvPatchScalarField
(
    const aupoixOmegaWallFunctionFvPatchScalarField& kwfpsf
)
:
    aupoixOmegaWallFunctionFvPatchScalarField(kwfpsf, kwfpsf.internalField())
{}


aupoixOmegaWallFunctionFvPatchScalarField::
aupoixOmegaWallFunctionFvPatchScalarField
(
    const aupoixOmegaWallFunctionFvPatchScalarField& kwfpsf,
    const DimensionedField<scalar, volMesh>& iF
)
:
    fixedValueFvPatchField<scalar>(kwfpsf, iF),
    kn_(kwfpsf.kn_),
    correlation_(kwfpsf.correlation_),
    wallCoeffs_(kwfpsf.wallCoeffs_)
{
    checkType();
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //


void aupoixOmegaWallFunctionFvPatchScalarField::updateCoeffs()
{
    if (updated())
    {
        return;
    }

    const turbulenceModel& turbModel = db().lookupObject<turbulenceModel>
    (
        IOobject::groupName
        (
            turbulenceModel::propertiesName,
            internalField().group()
        )
    );

    scalarField newOmegaValues(this->patchInternalField());

    const label patchi = patch().index();

    const tmp<scalarField> tnuw = turbModel.nu(patchi);
    const scalarField& nuw = tnuw();

    const tmp<scalarField> tnutw = turbModel.nut(patchi);
    const scalarField& nutw = tnutw();

    const fvPatchVectorField& Uw = turbModel.U().boundaryField()[patchi];

    const scalarField magGradUw(mag(Uw.snGrad()));

    // Set omega values on patch
    forAll(nutw, facei)
    {
        // friction velocity
        scalar utau = max(1.0e-6, sqrt((nutw[facei] + nuw[facei])*
                      magGradUw[facei]));
        // roughness Reynolds number
        scalar knPlus = kn_*utau/nuw[facei];

        // new value for omega on patch face, Aupoix (2015)
        newOmegaValues[facei] = wallValuePlus(knPlus)*sqr(utau)/nuw[facei];
    }
    this->operator==(newOmegaValues);

    fixedValueFvPatchField<scalar>::updateCoeffs();
}


void aupoixOmegaWallFunctionFvPatchScalarField::write(Ostream& os) const
{
    writeLocalEntries(os);
    fixedValueFvPatchField<scalar>::write(os);
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

makePatchTypeField
(
    fvPatchScalarField,
    aupoixOmegaWallFunctionFvPatchScalarField
);

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //
