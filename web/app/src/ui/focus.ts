// Where the focus goes after a step that changes the search form for the user.

/**
 * Moves focus to the subject's database, with the database in view: after "Use as Database (-db)" on a makeblastdb run
 * (SearchPanel.focusDatabase), and after `Make database` puts its database into the form (MakeDatabase.vue).
 */
export function focusSubjectDatabase(): void {
  document.querySelector('[data-testid="subject-db-block"]')?.scrollIntoView({ block: 'center' });
  document.querySelector<HTMLElement>('[data-testid="subject-source-database"]')?.focus({ preventScroll: true });
}
