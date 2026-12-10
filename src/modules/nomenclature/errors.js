/* A refusal by the nomenclature rules: a name that does not describe a valid structure, or a
   structure that needs a rule not yet implemented. Any other exception is a defect in the code: it
   is never taken for a refusal, so that it is not hidden behind a missing name. */
export class NomenclatureError extends Error {
  constructor(message) {
    super(message);
    this.name = 'NomenclatureError';
  }
}

/* For a catch block that handles refusals: anything else is thrown again. */
export function rethrowUnlessRefusal(error) {
  if (!(error instanceof NomenclatureError)) throw error;
}
